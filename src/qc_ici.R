# Run in RStudio with this project open:
# source('src/qc_ici.R')
# A is an explicit example export, not an endorsement of its provenance.
run_ici_qc <- function(parent_file, output_dir) {
  stopifnot(requireNamespace('ICIKendallTau', quietly = TRUE))
  d <- read.csv(parent_file, check.names = FALSE)
  cols <- grep('^(Helsley|MtdBlank|PoolQC)', names(d), value = TRUE)
  x <- as.matrix(d[, cols, drop = FALSE])
  storage.mode(x) <- 'double'
  stopifnot(!any(is.infinite(x)), !any(x < 0, na.rm = TRUE))
  # Working assumption: zero denotes nondetection. Confirm upstream export semantics.
  x[x == 0] <- NA_real_
  x <- x[rowSums(!is.na(x)) >= 2, , drop = FALSE]
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  # All columns for inspection; do not mix blanks into a biological reference profile.
  # Explicit diag_good=FALSE makes the diagonal a correlation diagonal.
  fit <- ICIKendallTau::ici_kendalltau(
    x, global_na = c(NA_real_, Inf), perspective = 'global',
    diag_good = FALSE, return_matrix = TRUE)
  saveRDS(fit, file.path(output_dir, 'ici_results.rds'))
  for (nm in c('cor', 'raw', 'completeness', 'taumax')) {
    write.csv(fit[[nm]], file.path(output_dir, paste0('ici_', nm, '.csv')))
  }
  pdf(file.path(output_dir, 'ici_heatmap.pdf'), width = 12, height = 11)
  heatmap(fit$cor, Rowv = NA, Colv = NA, scale = 'none',
          margins = c(20, 20), cexRow = 0.45, cexCol = 0.45,
          main = 'ICI sample similarity: inspect alongside completeness')
  dev.off()
  capture.output(sessionInfo(), file = file.path(output_dir, 'sessionInfo.txt'))
  invisible(fit)
}
# Example (run only after choosing the appropriate export):
# fit <- run_ici_qc('data/posHILIC/A/parent.csv', 'analysis/ici/posHILIC_A')
# Compare the broad matrix above with a blank-filtered version as a sensitivity check.
# Review ?ICIKendallTau::test_left_censorship before interpreting missingness as low abundance.
