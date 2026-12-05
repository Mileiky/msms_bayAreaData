# Completed copy of analysis_one.R: PCA and ICI heatmaps for all four modes.
# Run with the project as the working directory:
# source('src/analysis_one_completed.R')
# Outputs: graph/analysis_one_completed/<mode>/
# The original analysis_one.R is retained unchanged.

suppressPackageStartupMessages({
  library(SummarizedExperiment)
  library(ggplot2)
  library(ComplexHeatmap)
})
required <- c('jsonlite', 'readxl', 'ICIKendallTau', 'circlize', 'ggrepel')
stopifnot(all(vapply(required, requireNamespace, logical(1), quietly = TRUE)))
if (!file.exists('data/helsley_sample_list.xlsx')) {
  stop('Open the msms_bayAreaData project or set its directory as the working directory.')
}
output_root <- file.path('graph', 'analysis_one_completed')
dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
# Display settings only: correlation values are unchanged.
# Use matching limits within each assay family; retain all off-diagonal values.
heatmap_limits <- list(negHILIC = c(0.3, 1), posHILIC = c(0.3, 1),
  negLIPIDS = c(0.4, 1), posLIPIDS = c(0.4, 1))

# Match the specimen suffix, not the acquisition-order Helsley number.
getID <- function(longID) {
  biological <- grepl('^Helsley', longID)
  ids <- rep(NA_character_, length(longID))
  # Some posLIPIDS filenames have an additional acquisition suffix, e.g. 4-004_2.
  ids[biological] <- sub('^.*_([0-9]+)-[0-9]+(?:_[0-9]+)? Peak height$',
    '\\1', longID[biological], perl = TRUE)
  ids
}

makeSE <- function(dataset, metadata, mode) {
  intensity <- as.matrix(dataset$sample_intensities)
  storage.mode(intensity) <- 'double'
  stopifnot(all(is.finite(intensity)), all(intensity >= 0))
  ids <- getID(colnames(intensity))
  biological <- grepl('^Helsley', colnames(intensity))
  matched <- match(ids, metadata[['Sample Label']])
  if (any(is.na(matched[biological]))) stop(mode, ': unmatched biological sample IDs')
  sample_metadata <- as.data.frame(metadata[matched, , drop = FALSE])
  rownames(sample_metadata) <- colnames(intensity)
  sample_metadata$intensityID <- colnames(intensity)
  sample_metadata$extractedID <- ids
  sample_metadata$sample_type <- ifelse(biological, 'Sample',
    ifelse(grepl('^PoolQC', colnames(intensity)), 'Pooled QC', 'Blank'))
  rownames(intensity) <- paste0(mode, '_', seq_len(nrow(intensity)))
  # Unique row IDs retain distinct aggregate entries even when m/z repeats.
  feature_metadata <- S4Vectors::DataFrame(
    feature_id = rownames(intensity), mz = dataset[['m/z']], rt = dataset$rt,
    row.names = rownames(intensity))
  SummarizedExperiment(assays = list(abundance = intensity),
    rowData = feature_metadata, colData = S4Vectors::DataFrame(sample_metadata))
}

getColData <- function(se_object) as.data.frame(colData(se_object))

# Preserve the original normalization: divide each column by the median of its
# positive intensities. Keep nondetections as NA in this working assay.
normalize_se <- function(se_object) {
  counts <- assay(se_object, 'abundance')
  counts[counts == 0] <- NA_real_
  medians <- apply(counts, 2, median, na.rm = TRUE)
  if (any(!is.finite(medians) | medians <= 0)) stop('Invalid normalization median')
  assay(se_object, 'normalized') <- sweep(counts, 2, medians, '/')
  colData(se_object)$normalization_median <- medians
  se_object
}

run_pca <- function(se_object, output_dir, mode) {
  counts <- assay(se_object, 'normalized')
  # Preserve the original exploratory PCA convention: nondetections become zero
  # only for PCA, followed by log1p. This can make missingness affect separation.
  counts[is.na(counts)] <- 0
  transformed <- log1p(counts)
  keep <- apply(transformed, 1, var) > 0
  if (sum(keep) < 2 || ncol(counts) < 3) stop(mode, ': insufficient data for PCA')
  # prcomp expects samples in rows; center features without unit-variance scaling.
  fit <- prcomp(t(transformed[keep, , drop = FALSE]), center = TRUE, scale. = FALSE)
  variance <- fit$sdev^2 / sum(fit$sdev^2)
  variance_table <- data.frame(component = paste0('PC', seq_along(variance)),
    variance_fraction = variance, cumulative_fraction = cumsum(variance))
  scores <- cbind(as.data.frame(fit$x), getColData(se_object))
  scores$sample_label <- paste0('S', scores$extractedID)
  p <- ggplot(scores, aes(PC1, PC2, color = treatment)) +
    geom_line(aes(group = patient), color = 'grey75', linewidth = 0.4) +
    geom_point(aes(shape = patient), size = 3) +
    scale_shape_manual(values = c(16, 17, 15, 18, 3, 7, 8, 0)) +
    scale_color_manual(values = c('Normal adjacent' = '#377EB8', 'Cancerous' = '#E41A1C')) +
    ggrepel::geom_text_repel(aes(label = sample_label), seed = 42, show.legend = FALSE) +
    labs(title = paste(mode, '- biological-sample PCA'),
      subtitle = 'Positive-median normalization; log1p; nondetections set to zero for PCA',
      x = sprintf('PC1 (%.1f%%)', 100 * variance[1]),
      y = sprintf('PC2 (%.1f%%)', 100 * variance[2]), color = 'Treatment', shape = 'Patient') +
    theme_bw()
  ggsave(file.path(output_dir, 'pca.png'), p, width = 10, height = 7, dpi = 300)
  ggsave(file.path(output_dir, 'pca.pdf'), p, width = 10, height = 7)
  write.csv(scores, file.path(output_dir, 'pca_scores.csv'), row.names = FALSE)
  write.csv(variance_table, file.path(output_dir, 'pca_variance.csv'), row.names = FALSE)
  loadings <- cbind(as.data.frame(rowData(se_object))[keep, , drop = FALSE], fit$rotation)
  write.csv(loadings, file.path(output_dir, 'pca_loadings.csv'), row.names = FALSE)
  saveRDS(fit, file.path(output_dir, 'pca_model.rds'))
  list(scores = scores, variance = variance_table, features = sum(keep))
}

run_heatmap <- function(se_object, output_dir, mode) {
  # ICI handles missingness directly. Do not use PCA's zero-filled matrix here.
  x <- assay(se_object, 'normalized')
  keep <- rowSums(!is.na(x)) >= 2
  x <- x[keep, , drop = FALSE]
  if (nrow(x) < 2) stop(mode, ': insufficient features for ICI')
  info <- getColData(se_object)
  biological <- info$sample_type == 'Sample'
  stopifnot(all(info$sample_type %in% c('Sample', 'Pooled QC')))
  labels <- ifelse(biological, paste0('S', info$extractedID),
    sub('^PoolQC0*([0-9]+)_.*$', 'PoolQC\\1', info$intensityID))
  stopifnot(!anyDuplicated(labels))
  colnames(x) <- labels
  # Full aggregate matrix: no random feature subsampling.
  fit <- ICIKendallTau::ici_kendalltau(x, global_na = c(NA_real_, Inf),
    perspective = 'global', diag_good = FALSE, return_matrix = TRUE)
  correlation <- fit$cor
  if (any(!is.finite(correlation))) stop(mode, ': undefined ICI correlations; inspect missingness')
  stopifnot(identical(dim(correlation), c(ncol(x), ncol(x))))
  dimnames(correlation) <- list(labels, labels)
  # Biological samples first in numeric order, then pooled QCs in injection order.
  bio_indices <- which(biological)
  qc_indices <- which(!biological)
  sample_order <- c(bio_indices[order(as.integer(info$extractedID[bio_indices]))],
    qc_indices[order(info$intensityID[qc_indices])])
  annotations <- data.frame(Treatment = info$treatment, Patient = info$patient,
    row.names = labels)
  annotations[!biological, ] <- 'Pooled QC'
  patient_ids <- sort(unique(info$patient[biological]))
  patient_colors <- c(setNames(grDevices::hcl.colors(length(patient_ids), 'Dark 3'),
    patient_ids), 'Pooled QC' = '#999999')
  colors <- list(Treatment = c('Normal adjacent' = '#377EB8', 'Cancerous' = '#E41A1C',
    'Pooled QC' = '#E69F00'),
    Patient = patient_colors)
  limits <- heatmap_limits[[mode]]
  off_diagonal <- correlation[row(correlation) != col(correlation)]
  if (min(off_diagonal) < limits[1] || max(correlation) > limits[2] + 1e-10) {
    stop(mode, ': correlations exceed the configured heatmap limits; update heatmap_limits')
  }
  color_breaks <- c(limits[1], mean(limits), limits[2])
  plot_heatmap <- function() {
    ht <- Heatmap(correlation, name = 'ICI',
      col = circlize::colorRamp2(color_breaks, c('#2166AC', 'white', '#B2182B')),
      heatmap_legend_param = list(at = color_breaks,
        labels = format(color_breaks, trim = TRUE)),
      cluster_rows = FALSE, cluster_columns = FALSE,
      row_order = sample_order, column_order = sample_order,
      top_annotation = HeatmapAnnotation(df = annotations, col = colors),
      left_annotation = rowAnnotation(df = annotations, col = colors,
        show_annotation_name = FALSE),
      column_title = paste(mode, '- biological samples and pooled QCs: ICI similarity'),
      row_names_gp = grid::gpar(fontsize = 9), column_names_gp = grid::gpar(fontsize = 9))
    draw(ht, merge_legends = TRUE)
  }
  grDevices::png(file.path(output_dir, 'ici_heatmap.png'), width = 11, height = 9,
    units = 'in', res = 300)
  tryCatch(plot_heatmap(), finally = grDevices::dev.off())
  grDevices::pdf(file.path(output_dir, 'ici_heatmap.pdf'), width = 11, height = 9)
  tryCatch(plot_heatmap(), finally = grDevices::dev.off())
  saveRDS(fit, file.path(output_dir, 'ici_results.rds'))
  write.csv(data.frame(scale_min = limits[1], scale_midpoint = mean(limits),
    scale_max = limits[2], off_diagonal_min = min(off_diagonal),
    off_diagonal_max = max(off_diagonal)),
    file.path(output_dir, 'heatmap_color_scale.csv'), row.names = FALSE)
  for (nm in c('cor', 'raw', 'completeness', 'taumax')) {
    mat <- fit[[nm]]
    if (!is.matrix(mat) || !identical(dim(mat), dim(correlation))) {
      stop(mode, ': unexpected ICI result format for ', nm)
    }
    dimnames(mat) <- list(labels, labels)
    write.csv(mat, file.path(output_dir, paste0('ici_', nm, '.csv')))
  }
  write.csv(data.frame(feature_id = rownames(x)), file.path(output_dir, 'ici_features.csv'),
    row.names = FALSE)
  write.csv(data.frame(sample_label = labels[sample_order],
    sample_type = info$sample_type[sample_order], intensityID = info$intensityID[sample_order]),
    file.path(output_dir, 'heatmap_sample_order.csv'), row.names = FALSE)
  list(features = nrow(x), order = labels[sample_order])
}

# Metadata and all four datasets ----
metadata <- as.data.frame(readxl::read_xlsx('data/helsley_sample_list.xlsx',
  range = readxl::cell_cols(1:8)))
metadata <- metadata[!is.na(metadata[['Sample Label']]), , drop = FALSE]
metadata[['Sample Label']] <- as.character(metadata[['Sample Label']])
stopifnot(!anyDuplicated(metadata[['Sample Label']]))
modes <- c('negHILIC', 'negLIPIDS', 'posHILIC', 'posLIPIDS')
analysis_results <- list()
summary_rows <- list()
for (mode in modes) {
  message('Analyzing ', mode)
  output_dir <- file.path(output_root, mode)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  dataset <- jsonlite::fromJSON(file.path('data', mode, 'run_aggregate.json'))
  se <- normalize_se(makeSE(dataset, metadata, mode))
  # Explicit sample type avoids selecting a blank/QC accidentally via metadata.
  patients <- se[, colData(se)$sample_type == 'Sample']
  info <- getColData(patients)
  stopifnot(!anyDuplicated(info$extractedID), !anyNA(info$species),
    !anyNA(info$treatment), !anyNA(info$patient))
  write.csv(getColData(se), file.path(output_dir, 'sample_metadata.csv'), row.names = FALSE)
  pca <- run_pca(patients, output_dir, mode)
  heatmap_samples <- se[, colData(se)$sample_type %in% c('Sample', 'Pooled QC')]
  heatmap <- run_heatmap(heatmap_samples, output_dir, mode)
  analysis_results[[mode]] <- list(se = se, pca = pca, heatmap = heatmap)
  summary_rows[[mode]] <- data.frame(mode = mode, aggregate_features = nrow(se),
    biological_samples = ncol(patients), patients = length(unique(info$patient)),
    pooled_qcs = sum(colData(heatmap_samples)$sample_type == 'Pooled QC'),
    pca_features = pca$features, ici_features = heatmap$features,
    PC1_percent = 100 * pca$variance$variance_fraction[1],
    PC2_percent = 100 * pca$variance$variance_fraction[2])
}
write.csv(do.call(rbind, summary_rows), file.path(output_root, 'analysis_summary.csv'),
  row.names = FALSE)
capture.output(sessionInfo(), file = file.path(output_root, 'sessionInfo.txt'))
message('Finished. Results saved to ', output_root)
