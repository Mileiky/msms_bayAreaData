# Bay Area MS/MS QC/QA ----
# Open this RStudio project, then source("src/GPT_analysis_one.R").
# Plots and tables go to graphs/GPT_QCQA/<mode>/<export>/.

# Load packages ----
library(tidyverse)
library(ICIKendallTau)
library(visualizationQualityControl)
library(ComplexHeatmap)
library(circlize)

# Settings ----
blank_cutoff <- 3
rsd_cutoff <- 30                      # Percent; a review flag, not automatic removal.
heatmap_features <- 1000              # Larger matrices overflow in Windows ICI 1.2.21.
heatmap_seed <- 42
# Zeros are assumed to mean nondetection. Keep A-D separate; their provenance is unresolved.
# The heatmap uses a random subset; the other three checks use the full table.

# Import all parent tables for the four acquisition modes ----
parent_files <- Sys.glob("data/*/*/parent.csv")
parent_files <- parent_files[str_detect(parent_files,
  "^data/(negHILIC|posHILIC|negLIPIDS|posLIPIDS)/[A-D]/parent.csv$")]
stopifnot(length(parent_files) > 0)
export_names <- str_remove(str_remove(parent_files, "^data/"), "/parent.csv$")
parent_data <- set_names(parent_files, export_names) %>%
  map(~ read_csv(.x, show_col_types = FALSE, name_repair = "minimal"))
qc_results <- list()                  # Named results remain available in RStudio.

# Run the same four checks for each mode/export ----
for (export_name in names(parent_data)) {
  message("QC/QA: ", export_name)
  output_dir <- file.path("graphs/GPT_QCQA", export_name)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  parent <- parent_data[[export_name]]
  intensity <- parent %>% select(matches("^(Helsley|MtdBlank|PoolQC)")) %>% as.matrix()
  stopifnot(is.numeric(intensity), all(is.finite(intensity)), all(intensity >= 0),
            !anyDuplicated(parent$`row ID`))
  sample_type <- case_when(
    str_detect(colnames(intensity), "^Helsley") ~ "Sample",
    str_detect(colnames(intensity), "^MtdBlank") ~ "Blank",
    TRUE ~ "Pooled_QC")
  bio <- sample_type == "Sample"
  blank <- sample_type == "Blank"
  qc <- sample_type == "Pooled_QC"
  stopifnot(sum(bio) >= 2, sum(blank) >= 1, sum(qc) >= 2)
  labels <- colnames(intensity) %>% str_remove(" Peak height$") %>%
    str_replace("_MX[0-9]+_(posBA|negBA|posLIPIDS|negLIPIDS)_", "_")
  missing_intensity <- intensity
  missing_intensity[missing_intensity == 0] <- NA_real_
  dimnames(missing_intensity) <- list(as.character(parent$`row ID`), labels)
  sample_colors <- c(Sample = "#377EB8", Blank = "#999999", Pooled_QC = "#E69F00")

  # 1. Correlation heatmap and sample diagnostics ----
  heatmap_data <- missing_intensity[rowSums(!is.na(missing_intensity)) > 0, , drop = FALSE]
  set.seed(heatmap_seed)
  selected <- sort(sample.int(nrow(heatmap_data), min(heatmap_features, nrow(heatmap_data))))
  heatmap_data <- heatmap_data[selected, , drop = FALSE]
  correlations <- ici_kendalltau(heatmap_data, global_na = c(NA_real_, Inf),
                                perspective = "global", diag_good = FALSE)
  annotation <- data.frame(type = sample_type, row.names = labels)
  heatmap_plot <- visqc_heatmap(
    correlations$cor, colorRamp2(c(-1, 0, 1), c("#2166AC", "white", "#B2182B")),
    paste(export_name, "- ICI correlation:", nrow(heatmap_data), "sampled features"),
    row_color_data = annotation, row_color_list = list(type = sample_colors),
    col_color_data = annotation, col_color_list = list(type = sample_colors),
    row_order = seq_along(labels), column_order = seq_along(labels),
    row_labels = labels, row_names_side = "left", name = "ICI")
  png(file.path(output_dir, "01_visqc_heatmap.png"), width = 14, height = 12, units = "in", res = 300)
  draw(heatmap_plot)
  dev.off()
  write_csv(tibble(row_id = rownames(heatmap_data)), file.path(output_dir, "01_heatmap_feature_ids.csv"))
  # Retain completeness and raw correlation alongside the scaled heatmap.
  saveRDS(correlations, file.path(output_dir, "01_correlations.rds"))

  sample_qc <- tibble(column = colnames(intensity), label = labels, type = sample_type,
    total_peak_height = colSums(intensity), detected_features = colSums(intensity > 0),
    missing_fraction = colMeans(intensity == 0))
  sample_plot <- sample_qc %>%
    transmute(label = factor(label, levels = labels), type,
              `log10 summed peak height` = log10(pmax(total_peak_height, 1)),
              `Nondetections (%)` = 100 * missing_fraction) %>%
    pivot_longer(-c(label, type), names_to = "measure", values_to = "value") %>%
    ggplot(aes(label, value, fill = type)) + geom_col() +
    facet_wrap(~ measure, ncol = 1, scales = "free_y") +
    scale_fill_manual(values = sample_colors) + theme_bw() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 8)) +
    labs(title = export_name, subtitle = "Exported signal, not chromatographic TIC; file-column order",
         x = NULL, y = NULL, fill = NULL)
  ggsave(file.path(output_dir, "01_sample_diagnostics.png"), sample_plot, width = 12, height = 9, dpi = 300)
  write_csv(sample_qc, file.path(output_dir, "01_sample_qc.csv"))

  # 2. Left-censorship test ----
  # Biological samples only, before filtering/imputation. Groups are currently unknown.
  # When groups are available, pass their aligned labels as sample_classes.
  biological_data <- missing_intensity[, bio, drop = FALSE]
  biological_data <- biological_data[rowSums(!is.na(biological_data)) > 0, , drop = FALSE]
  left_censorship <- NULL
  if (anyNA(biological_data)) {
    left_censorship <- test_left_censorship(biological_data, global_na = c(NA_real_, Inf))
    capture.output(left_censorship, file = file.path(output_dir, "02_left_censorship.txt"))
  } else {
    writeLines("Not testable: no partially observed biological features.",
               file.path(output_dir, "02_left_censorship.txt"))
  }
  # Read the success proportion and confidence interval, not just the p-value.
  # Significance supports low-abundance missingness; it does not explain every zero.

  # 3. Blank contamination ----
  feature_qc <- tibble(row_id = parent$`row ID`, mz = parent$`row m/z`, rt = parent$`row retention time`,
    sample_median = apply(intensity[, bio, drop = FALSE], 1, median),
    blank_median = apply(intensity[, blank, drop = FALSE], 1, median),
    blank_max = apply(intensity[, blank, drop = FALSE], 1, max)) %>%
    mutate(sample_blank_ratio = if_else(blank_median > 0, sample_median / blank_median,
                                        if_else(sample_median > 0, Inf, NA_real_)),
           blank_pass = sample_median > 0 & sample_median >= blank_cutoff * blank_median,
           blank_max_pass = sample_median > 0 & sample_median >= blank_cutoff * blank_max)
  # The maximum-blank flag helps reveal contamination hidden by a zero median blank.
  blank_plot <- ggplot(feature_qc, aes(log10(blank_median + 1), log10(sample_median + 1))) +
    geom_point(alpha = .2, size = .4, color = "#377EB8") +
    stat_function(fun = function(x) log10(blank_cutoff * (10^x - 1) + 1), color = "red") +
    theme_bw() + labs(title = paste(export_name, "- blank comparison"),
      subtitle = paste("Red line: sample =", blank_cutoff, "x blank; +1 used only for plotting"),
      x = "log10(median blank + 1)", y = "log10(median sample + 1)")
  ggsave(file.path(output_dir, "03_blank_comparison.png"), blank_plot, width = 8, height = 6, dpi = 300)

  # 4. Pooled-QC reproducibility ----
  qc_intensity <- intensity[, qc, drop = FALSE]
  qc_rsd <- 100 * apply(qc_intensity, 1, sd) / rowMeans(qc_intensity)
  qc_rsd[rowMeans(qc_intensity > 0) < 1] <- NA_real_  # Do not use only the detected QCs.
  feature_qc <- feature_qc %>% mutate(
    sample_detection = rowMeans(intensity[, bio, drop = FALSE] > 0),
    qc_detection = rowMeans(qc_intensity > 0), qc_mean = rowMeans(qc_intensity),
    qc_rsd_pct = qc_rsd, qc_pass = !is.na(qc_rsd_pct) & qc_rsd_pct <= rsd_cutoff,
    blank_and_qc_pass = blank_pass & qc_pass)
  rsd_plot <- ggplot(filter(feature_qc, !is.na(qc_rsd_pct)), aes(qc_rsd_pct)) +
    geom_histogram(bins = 50, fill = "#E69F00") + geom_vline(xintercept = rsd_cutoff, color = "red") +
    theme_bw() + labs(title = paste(export_name, "- pooled-QC RSD"),
      subtitle = "Only features detected in every QC; estimates from three QCs are imprecise",
      x = "QC RSD (%)", y = "Features")
  detection_plot <- tibble(detected_qcs = factor(rowSums(qc_intensity > 0), levels = 0:sum(qc))) %>%
    ggplot(aes(detected_qcs)) + geom_bar(fill = "#E69F00") + scale_x_discrete(drop = FALSE) +
    theme_bw() + labs(title = paste(export_name, "- pooled-QC detection"),
                      x = "Number of QCs with detection", y = "Features")
  ggsave(file.path(output_dir, "04_qc_rsd.png"), rsd_plot, width = 9, height = 6, dpi = 300)
  ggsave(file.path(output_dir, "04_qc_detection.png"), detection_plot, width = 8, height = 6, dpi = 300)
  write_csv(feature_qc, file.path(output_dir, "04_feature_qc.csv"), na = "")
  qc_results[[export_name]] <- list(sample_qc = sample_qc, feature_qc = feature_qc,
                                   left_censorship = left_censorship, correlations = correlations)
}

# Results remain in qc_results, with one entry per mode/export.
# Review flags before exclusions; no normalization, imputation or drift correction is applied.
capture.output(sessionInfo(), file = "graphs/GPT_QCQA/sessionInfo.txt")
message("Finished. Plots and results: graphs/GPT_QCQA/")
