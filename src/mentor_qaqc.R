# Reproduce with the project as working directory: source('src/mentor_qaqc.R')
# Command-line execution also supports an absolute script path from Windows/WSL.
script_arg <- grep('^--file=', commandArgs(), value = TRUE)
if (length(script_arg)) {
  setwd(dirname(dirname(normalizePath(sub('^--file=', '', script_arg[1]), winslash = '/'))))
}
if ('--inspect' %in% commandArgs(TRUE)) {
  options(max.print = 100)
  dir.create('graph/mentor_qaqc', recursive = TRUE, showWarnings = FALSE)
  sink('graph/mentor_qaqc/engine_inspection.txt', split = TRUE)
  ns <- asNamespace('ICIKendallTau')
  for (n in c('scale_and_reshape', 'ici_split',
      ls(ns)[grepl('max|scale|complete', ls(ns))])) {
    cat('\nFUNCTION ', n, '\n')
    print(get(n, ns))
  }
  x <- c(NA, NA, 1, 2, 3, 4)
  y <- c(NA, 1, NA, 2, 4, 3)
  print(ICIKendallTau::ici_kt(x, y, 'global'))
  print(cor(replace(x, is.na(x), 0), replace(y, is.na(y), 0), method = 'kendall'))
  for (n in c(1000, 28739, 121306)) {
    z <- cbind(a = seq_len(n), b = rev(seq_len(n)))
    cat('\nSIZE ', n, '\n')
    fit <- try(ICIKendallTau::ici_kendalltau(z, diag_good = FALSE))
    if (is.list(fit)) print(fit[c('raw', 'taumax')]) else print(fit)
  }
  sink()
  quit(save = 'no')
}

suppressPackageStartupMessages({library(ggplot2); library(ComplexHeatmap)})
stopifnot(all(vapply(c('readxl', 'jsonlite', 'ICIKendallTau', 'circlize',
  'viridisLite', 'ggrepel'), requireNamespace, logical(1), quietly = TRUE)))
output_root <- 'graph/mentor_qaqc'
redraw_only <- '--heatmaps-only' %in% commandArgs(TRUE)
manifest <- read.csv(file.path(output_root, 'input_manifest.csv'))
metadata <- as.data.frame(readxl::read_xlsx('data/helsley_sample_list.xlsx',
  range = readxl::cell_cols(1:8)))
metadata <- metadata[!is.na(metadata[['Sample Label']]), , drop = FALSE]
metadata[['Sample Label']] <- as.character(metadata[['Sample Label']])
stopifnot(!anyDuplicated(metadata[['Sample Label']]))
classes <- c('Blank', 'Pooled', 'Non-Cancerous', 'Tumor')
class_colors <- c(Blank = '#777777', Pooled = '#E69F00',
  'Non-Cancerous' = '#377EB8', Tumor = '#D62728')
all_medians <- all_pca <- all_scales <- all_validation <- all_groups <- list()
load_input <- function(job) {
  if (job$kind == 'parent') {
    d <- read.csv(job$input, check.names = FALSE)
    x <- as.matrix(d[, grepl('^(Helsley|MtdBlank|PoolQC)', names(d)), drop = FALSE])
  } else {
    d <- jsonlite::fromJSON(job$input)
    x <- as.matrix(d$sample_intensities)
  }
  storage.mode(x) <- 'double'
  stopifnot(nrow(x) == job$features, ncol(x) == 23, all(is.finite(x)), all(x >= 0))
  x
}
sample_info <- function(columns) {
  biological <- grepl('^Helsley', columns)
  ids <- rep(NA_character_, length(columns))
  ids[biological] <- sub('^.*_([0-9]+)-[0-9]+(?:_[0-9]+)? Peak height$',
    '\\1', columns[biological], perl = TRUE)
  idx <- match(ids, metadata[['Sample Label']])
  stopifnot(!anyNA(idx[biological]), setequal(ids[biological], as.character(1:17)))
  tissue <- rep('Blank', length(columns))
  tissue[grepl('^PoolQC', columns)] <- 'Pooled'
  treatment <- metadata$treatment[idx]
  tissue[biological] <- c('Normal adjacent' = 'Non-Cancerous', Cancerous = 'Tumor')[treatment[biological]]
  stopifnot(!anyNA(tissue))
  labels <- ifelse(biological, paste0('S', ids),
    ifelse(grepl('^PoolQC', columns), sub('^PoolQC0*([0-9]+)_.*$', 'PoolQC\\1', columns),
      sub('^MtdBlank0*([0-9]+)_.*$', 'Blank\\1', columns)))
  stopifnot(!anyDuplicated(labels), identical(as.integer(table(factor(tissue, levels = classes))), c(3L,3L,9L,8L)))
  data.frame(label = labels, specimen_id = ids, class = factor(tissue, levels = classes),
    patient = ifelse(biological, metadata$patient[idx], tissue), intensityID = columns,
    biological = biological)
}
pairs_to_fit <- function(path, labels) {
  pairs <- read.csv(path)
  p <- length(labels)
  stopifnot(nrow(pairs) == p*(p+1)/2)
  fit <- list()
  for (field in c('raw', 'taumax', 'completeness')) {
    mat <- matrix(NA_real_, p, p, dimnames = list(labels, labels))
    mat[cbind(pairs$i, pairs$j)] <- pairs[[field]]
    mat[cbind(pairs$j, pairs$i)] <- pairs[[field]]
    stopifnot(all(is.finite(mat)), max(abs(mat - t(mat))) < 1e-12)
    fit[[field]] <- mat
  }
  # Match ICIKendallTau::ici_kendalltau(scale_max=TRUE, diag_good=FALSE).
  fit$cor <- fit$raw/max(fit$taumax)
  stopifnot(max(abs(fit$cor)) <= 1+1e-10, max(abs(diag(fit$cor)-1)) < 1e-10,
    min(fit$completeness) >= 0, max(fit$completeness) <= 1)
  fit
}
save_plot <- function(plot, base, width = 11, height = 8) {
  ggsave(paste0(base, '.png'), plot, width = width, height = height, dpi = 200)
  ggsave(paste0(base, '.pdf'), plot, width = width, height = height)
}
run_pca <- function(x, info, directory, title, selection) {
  # Same normalization/transformation as earlier analysis, fit separately per subset.
  positive <- x; positive[positive == 0] <- NA_real_
  medians <- apply(positive, 2, median, na.rm = TRUE)
  stopifnot(all(is.finite(medians)), all(medians > 0))
  transformed <- log1p(sweep(x, 2, medians, '/'))
  keep <- apply(transformed, 1, var) > 0
  fit <- prcomp(t(transformed[keep, , drop = FALSE]), center = TRUE, scale. = FALSE)
  variance <- fit$sdev^2/sum(fit$sdev^2)
  scores <- cbind(info, as.data.frame(fit$x))
  p <- ggplot(scores, aes(PC1, PC2, color = class)) + geom_point(size = 3) +
    ggrepel::geom_text_repel(aes(label = label), seed = 42, max.overlaps = Inf, show.legend = FALSE) +
    scale_color_manual(values = class_colors, drop = FALSE) + theme_bw() +
    labs(title = paste(title, '- PCA:', selection),
      subtitle = sprintf('%s variable features; positive-median normalization, log1p, centered PCA',
        format(sum(keep), big.mark = ',')), color = 'Sample / tissue type',
      x = sprintf('PC1 (%.1f%%)', 100*variance[1]), y = sprintf('PC2 (%.1f%%)',100*variance[2])) +
    theme(legend.position = 'bottom')
  stem <- file.path(directory, paste0('pca_', selection))
  save_plot(p, stem)
  write.csv(scores, paste0(stem, '_scores.csv'), row.names = FALSE)
  write.csv(data.frame(component = paste0('PC', seq_along(variance)), variance_fraction = variance,
    cumulative_fraction = cumsum(variance)), paste0(stem, '_variance.csv'), row.names = FALSE)
  features <- read.csv(file.path(directory, 'features.csv'))
  write.csv(cbind(features[keep, ], as.data.frame(fit$rotation)),
    paste0(stem, '_loadings.csv'), row.names = FALSE)
  write.csv(data.frame(label = info$label, normalization_median = medians),
    paste0(stem, '_normalization.csv'), row.names = FALSE)
  saveRDS(fit, paste0(stem, '_model.rds'))
  data.frame(selection = selection, samples = ncol(x), input_features = nrow(x),
    variable_features = sum(keep), PC1_percent = 100*variance[1], PC2_percent = 100*variance[2])
}

# Pass 1: inspect every full matrix to choose common per-mode, per-view color limits.
scale_lowers <- list()
for (i in seq_len(nrow(manifest))) {
  job <- manifest[i, ]; directory <- file.path(output_root, job$mode, job$export)
  x <- load_input(job); info <- sample_info(colnames(x))
  fit <- pairs_to_fit(file.path(directory, 'ici_pairs.csv'), info$label)
  for (view in c('all_samples', 'biological_only')) {
    select <- if (view == 'all_samples') rep(TRUE, ncol(x)) else info$biological
    mat <- fit$cor[select, select]
    observed_min <- min(mat[lower.tri(mat)])
    key <- paste(job$mode, view, sep = '/')
    # Prefer 0.5, but expand downwards to include blanks/other lower correlations.
    lower <- min(0.5, floor(observed_min*10)/10)
    scale_lowers[[key]] <- min(lower, if (is.null(scale_lowers[[key]])) 0.5 else scale_lowers[[key]])
  }
}

for (i in seq_len(nrow(manifest))) {
  job <- manifest[i, ]; directory <- file.path(output_root, job$mode, job$export)
  title <- paste(job$mode, if (job$kind == 'parent') paste('parent pass',job$export) else 'annotated aggregate')
  message('Figures: ', title)
  x <- load_input(job); info <- sample_info(colnames(x))
  features <- read.csv(file.path(directory, 'features.csv'))
  fit <- pairs_to_fit(file.path(directory, 'ici_pairs.csv'), info$label)
  # Independent backend must agree with installed ICI on safe-size real-data inputs.
  if (!redraw_only) {
  validation <- as.matrix(read.csv(file.path(directory, 'engine_validation_input.csv'), check.names = FALSE))
  validation[validation == 0] <- NA_real_
  reference <- ICIKendallTau::ici_kendalltau(validation, global_na = c(NA_real_, Inf),
    perspective = 'global', diag_good = FALSE, return_matrix = TRUE)
  candidate <- pairs_to_fit(file.path(directory, 'engine_validation_pairs.csv'), colnames(validation))
  errors <- vapply(c('raw', 'cor', 'taumax', 'completeness'),
    function(field) max(abs(reference[[field]]-candidate[[field]])), numeric(1))
  write.csv(data.frame(quantity = names(errors), maximum_error = errors),
    file.path(directory, 'engine_validation.csv'), row.names = FALSE)
  stopifnot(all(is.finite(errors)), max(errors) < 1e-10)
  all_validation[[length(all_validation)+1]] <- data.frame(mode = job$mode, export = job$export,
    validation_features = nrow(validation), max_error = max(errors))
  }
  info$zero_percentage <- 100*colMeans(x == 0)
  write.csv(info, file.path(directory, 'sample_metadata.csv'), row.names = FALSE)
  for (field in c('cor','raw','taumax','completeness'))
    write.csv(fit[[field]], file.path(directory, paste0('ici_',field,'.csv')))
  saveRDS(fit, file.path(directory, 'ici_results.rds'))
  anno <- data.frame(Class = info$class, Patient = info$patient, row.names = info$label)
  patients <- sort(unique(info$patient[info$biological]))
  colors <- list(Class = class_colors, Patient = c(setNames(grDevices::hcl.colors(length(patients), 'Dark 3'),
    patients), Blank = '#777777', Pooled = '#E69F00'))
  numeric_order <- c(which(info$biological)[order(as.integer(info$specimen_id[info$biological]))],
    which(info$class == 'Pooled')[order(info$label[info$class == 'Pooled'])],
    which(info$class == 'Blank')[order(info$label[info$class == 'Blank'])])
  for (view in c('all_samples', 'biological_only')) {
    idx <- if (view == 'all_samples') seq_len(ncol(x)) else which(info$biological)
    mat <- fit$cor[idx, idx]; annotations <- anno[idx, , drop = FALSE]
    limits <- c(scale_lowers[[paste(job$mode,view,sep='/')]],1)
    breaks <- seq(limits[1],limits[2],length.out=50)
    all_scales[[length(all_scales)+1]] <- data.frame(mode=job$mode,export=job$export,view=view,
      minimum=limits[1],maximum=limits[2],observed_min=min(mat[lower.tri(mat)]),observed_max=max(mat[lower.tri(mat)]))
    tree <- hclust(as.dist(1-mat),method='average')
    for (ordering in c('numeric','clustered')) {
      cluster <- ordering == 'clustered'
      fixed <- match(info$label[numeric_order[numeric_order %in% idx]],rownames(mat))
      plot_heatmap <- function() {
        ht <- Heatmap(mat,name='ICI-Kt',col=circlize::colorRamp2(breaks,viridisLite::viridis(50)),
          cluster_rows=if(cluster) tree else FALSE,cluster_columns=if(cluster) tree else FALSE,
          row_order=if(cluster) NULL else fixed,column_order=if(cluster) NULL else fixed,
          row_dend_reorder=FALSE,column_dend_reorder=FALSE,
          top_annotation=HeatmapAnnotation(df=annotations,col=colors),
          left_annotation=rowAnnotation(df=annotations,col=colors,show_annotation_name=FALSE),
          heatmap_legend_param=list(at=seq(limits[1],1,length.out=4),
            labels=sprintf('%.2f',seq(limits[1],1,length.out=4))),
          column_title=paste(title,'\n',view,'-',ordering),
          row_title=sprintf('%s input features; no subsampling',format(nrow(x),big.mark=',')),
          row_names_gp=grid::gpar(fontsize=9),column_names_gp=grid::gpar(fontsize=9))
        draw(ht,merge_legends=TRUE)
      }
      base <- file.path(directory,paste0('heatmap_',view,'_',ordering))
      png(paste0(base,'.png'),width=12,height=10,units='in',res=200)
      tryCatch(plot_heatmap(),finally=dev.off())
      pdf(paste0(base,'.pdf'),width=12,height=10)
      tryCatch(plot_heatmap(),finally=dev.off())
      ordered_labels <- rownames(mat)[if(cluster) tree$order else fixed]
      write.csv(data.frame(position=seq_along(ordered_labels),label=ordered_labels),
        paste0(base,'_order.csv'),row.names=FALSE)
    }
  }
  if (redraw_only) next
  # Completeness companion in exactly the requested numeric order.
  plot_complete <- function() draw(Heatmap(fit$completeness,name='Completeness',
    col=circlize::colorRamp2(c(0,1),viridisLite::viridis(2)),cluster_rows=FALSE,cluster_columns=FALSE,
    row_order=numeric_order,column_order=numeric_order,
    top_annotation=HeatmapAnnotation(df=anno,col=colors),
    column_title=paste(title,'\nPairwise jointly observed feature fraction'),
    row_names_gp=grid::gpar(fontsize=9),column_names_gp=grid::gpar(fontsize=9)),merge_legends=TRUE)
  png(file.path(directory,'completeness.png'),width=12,height=10,units='in',res=200)
  tryCatch(plot_complete(),finally=dev.off())
  pdf(file.path(directory,'completeness.pdf'),width=12,height=10)
  tryCatch(plot_complete(),finally=dev.off())
  med <- do.call(rbind,lapply(seq_len(nrow(info)),function(j) {
    peers <- which(info$class == info$class[j] & seq_len(nrow(info)) != j)
    data.frame(label=info$label[j],class=info$class[j],patient=info$patient[j],peers=length(peers),
      median_ici=median(fit$cor[j,peers]),median_completeness=median(fit$completeness[j,peers]))
  }))
  med$class <- factor(med$class,levels=classes)
  write.csv(med,file.path(directory,'median_within_class_ici.csv'),row.names=FALSE)
  all_medians[[length(all_medians)+1]] <- cbind(mode=job$mode,export=job$export,med)
  p <- ggplot(med,aes(factor(label,levels=info$label[numeric_order]),median_ici,color=class)) +
    geom_point(size=3)+scale_color_manual(values=class_colors)+theme_bw()+
    theme(axis.text.x=element_text(angle=90,hjust=1),legend.position='bottom')+
    labs(title=paste(title,'- median within-class ICI-Kt'),
      subtitle='Self-correlations excluded; blanks and pooled QCs each compared within their own class',
      x=NULL,y='Median ICI-Kt',color='Sample / tissue type')
  save_plot(p,file.path(directory,'median_within_class_ici'))
  groups <- do.call(rbind,lapply(classes,function(cl) {
    ids <- which(info$class == cl); block <- fit$cor[ids,ids]; vals <- block[lower.tri(block)]
    data.frame(class=cl,samples=length(ids),unique_pairs=length(vals),median_ici=median(vals),
      minimum_ici=min(vals),maximum_ici=max(vals))
  }))
  write.csv(groups,file.path(directory,'class_pair_summary.csv'),row.names=FALSE)
  all_groups[[length(all_groups)+1]] <- cbind(mode=job$mode,export=job$export,groups)
  for (selection in c('all_samples','biological_only')) {
    select <- if(selection=='all_samples') rep(TRUE,ncol(x)) else info$biological
    result <- run_pca(x[,select,drop=FALSE],info[select,,drop=FALSE],directory,title,selection)
    all_pca[[length(all_pca)+1]] <- cbind(mode=job$mode,export=job$export,result)
  }
  gc()
}
summaries <- list(median_ici_summary=all_medians,pca_summary=all_pca,
  heatmap_scales=all_scales,engine_validation=all_validation,class_pair_summary=all_groups)
for (name in names(summaries)) if (length(summaries[[name]]))
  write.csv(do.call(rbind,summaries[[name]]),
    file.path(output_root,paste0(name,'.csv')),row.names=FALSE)
capture.output(sessionInfo(),file=file.path(output_root,'sessionInfo.txt'))
message('Complete: ',output_root)
