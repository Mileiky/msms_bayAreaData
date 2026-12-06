# Run from the project directory: Rscript src/analysis_one_all_modes.R
# Sourcing this file also leaves the assays and exploratory plots in analysis_results.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(SummarizedExperiment)
})

make_se <- function(dataset, metadata) {
  abundance <- as.matrix(dataset$sample_intensities)
  injections <- colnames(abundance)
  biological <- startsWith(injections, "Helsley")
  pooled <- startsWith(injections, "PoolQC")
  ids <- sub("^.*_([0-9]+)-[0-9]+(?:_[0-9]+)? Peak height$", "\\1",
             injections[biological], perl = TRUE)
  matched <- match(ids, metadata[["Sample Label"]])
  if (anyNA(matched) || anyDuplicated(ids) ||
      anyNA(metadata$treatment[matched]) || anyNA(metadata$species[matched])) {
    stop("Biological sample IDs must uniquely match complete metadata")
  }
  sample_info <- metadata[rep(NA_integer_, length(injections)), , drop = FALSE]
  sample_info[biological, ] <- metadata[matched, , drop = FALSE]
  sample_info$intensityID <- injections
  sample_info$extractedID <- NA_character_
  sample_info$extractedID[biological] <- ids
  sample_info$label <- sub("^([[:alpha:]]+)0*([0-9]+)_.*$", "\\1\\2", injections)
  sample_info$label[biological] <- paste0("S", ids)
  sample_info$class <- ifelse(biological, sample_info$treatment,
                              ifelse(pooled, "Pooled QC", "Blank"))
  stopifnot(!anyDuplicated(sample_info$label))

  SummarizedExperiment(
    assays = list(abundance = abundance),
    rowData = S4Vectors::DataFrame(denovo = I(dataset$denovo), dbsearch = I(dataset$dbsearch)),
    colData = S4Vectors::DataFrame(sample_info, row.names = injections)
  )
}

normalize_se <- function(se) {
  counts <- assay(se, "abundance")
  counts[counts == 0] <- NA_real_
  medians <- matrixStats::colMedians(counts, na.rm = TRUE)
  if (any(!is.finite(medians) | medians <= 0)) stop("Invalid normalization median")
  assay(se, "normalized") <- sweep(counts, 2, medians, "/")
  se
}

save_heatmap <- function(correlation, info, mode, output_dir, class_colors) {
  indices <- order(match(info$class, names(class_colors)),
                   suppressWarnings(as.integer(info$extractedID)), info$label)
  annotations <- data.frame(Class = info$class, row.names = info$label)
  colors <- list(Class = class_colors)
  breaks <- seq(min(0, min(correlation)), 1, length.out = 50)
  heatmap <- ComplexHeatmap::Heatmap(
    correlation, name = "ICI Kendall tau",
    col = circlize::colorRamp2(breaks, viridisLite::viridis(length(breaks))),
    column_title = paste(mode, "sample correlation"),
    top_annotation = ComplexHeatmap::HeatmapAnnotation(df = annotations, col = colors),
    left_annotation = ComplexHeatmap::rowAnnotation(df = annotations, col = colors,
                                                     show_annotation_name = FALSE),
    cluster_rows = FALSE, cluster_columns = FALSE,
    row_order = indices, column_order = indices
  )
  grDevices::png(file.path(output_dir, paste0(mode, "_heatmap.png")),
                 width = 10, height = 8, units = "in", res = 180)
  tryCatch(ComplexHeatmap::draw(heatmap, merge_legends = TRUE),
           finally = grDevices::dev.off())
}

run_mode <- function(mode, metadata, output_dir) {
  message("Analyzing ", mode)
  class_colors <- c("Cancerous" = "#D55E00", "Normal adjacent" = "#0072B2",
                    "Pooled QC" = "#009E73", "Blank" = "#777777")
  dataset <- jsonlite::fromJSON(file.path("data", mode, "run_aggregate.json"))
  se <- normalize_se(make_se(dataset, metadata))
  info <- as.data.frame(colData(se))
  biological <- !is.na(info$extractedID)
  stopifnot(all(info$class %in% names(class_colors)))

  counts <- assay(se, "normalized")
  colnames(counts) <- info$label
  correlation <- ICIKendallTau::ici_kendalltau(counts)$cor
  if (any(!is.finite(correlation))) stop(mode, " has undefined correlations")
  patient_cor <- correlation[biological, biological, drop = FALSE]
  scores <- visualizationQualityControl::median_correlations(
    patient_cor, info$treatment[biological]
  ) |>
    left_join(data.frame(sample_id = info$label, specimen_id = info$extractedID,
                         injection_id = info$intensityID), by = "sample_id") |>
    group_by(sample_class) |>
    mutate(
      q1 = quantile(med_cor, 0.25),
      iqr = IQR(med_cor),
      lower_fence = q1 - 1.5 * iqr,
      is_outlier = med_cor < lower_fence
    ) |>
    ungroup()

  save_heatmap(correlation, info, mode, output_dir, class_colors)
  outliers <- scores |>
    filter(is_outlier) |>
    select(sample_id, specimen_id, sample_class, med_cor, lower_fence, injection_id)
  write.csv(outliers, file.path(output_dir, paste0(mode, "_outliers.csv")),
            row.names = FALSE)
  message(mode, " outliers: ", nrow(outliers))

  # Retain the abundance boxplot and PCA plot for interactive use.
  raw_counts <- tibble::as_tibble(assay(se, "abundance")) |>
    tidyr::pivot_longer(everything(), names_to = "injection", values_to = "value")
  boxplot <- ggplot(filter(raw_counts, value > 0), aes(log10(value), injection)) +
    geom_boxplot()
  pca_counts <- counts[, biological, drop = FALSE]
  pca_counts[is.na(pca_counts)] <- 0
  pca <- prcomp(t(log1p(pca_counts)), scale. = FALSE)
  pca_scores <- cbind(as.data.frame(pca$x), info[biological, , drop = FALSE])
  pca_plot <- ggplot(pca_scores, aes(PC1, PC2, color = treatment)) +
    geom_point(size = 3)
  median_plot <- ggplot(scores, aes(sample_class, med_cor, color = sample_class)) +
    ggforce::geom_sina(aes(shape = is_outlier), size = 3, maxwidth = 0.2, seed = 43) +
    ggrepel::geom_text_repel(aes(label = sample_id), stat = ggforce::StatSina,
                            maxwidth = 0.2, seed = 43, show.legend = FALSE) +
    scale_color_manual(values = class_colors, name = "Treatment") +
    scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 17), name = "Outlier") +
    labs(title = paste(mode, "within-treatment sample correlation"),
         x = "Treatment", y = "Median ICI Kendall tau") +
    theme_minimal()
  ggsave(file.path(output_dir, paste0(mode, "_median_correlation.png")),
         median_plot, width = 8, height = 6, dpi = 180)

  list(se = se, correlation = correlation, scores = scores, outliers = outliers,
       boxplot = boxplot, pca_plot = pca_plot, median_plot = median_plot)
}

output_dir <- file.path("graph", "analysis_one_all_modes")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
metadata <- readxl::read_xlsx("data/helsley_sample_list.xlsx", range = readxl::cell_cols(1:8))
metadata <- filter(metadata, !is.na(.data[["Sample Label"]]))
metadata[["Sample Label"]] <- as.character(metadata[["Sample Label"]])
stopifnot(!anyDuplicated(metadata[["Sample Label"]]))
modes <- c("negHILIC", "negLIPIDS", "posHILIC", "posLIPIDS")
analysis_results <- setNames(lapply(modes, run_mode, metadata = metadata,
                                   output_dir = output_dir), modes)
