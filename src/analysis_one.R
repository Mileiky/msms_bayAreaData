#' R script for analyzing annotated pathway data produced from a West Coast lab
#' Last modified by Kyle, 12/2/2026

# Load packages ----
library(tidyverse)
library("ggthemes")
library(jsonlite)
library(skimr)
library(janitor)
library(ggrepel)
library(SummarizedExperiment)

library(ICIKendallTau)
library(visualizationQualityControl)
library(ComplexHeatmap)
library(viridis)
library(ggforce)

library(DESeq2)

# Functions ----
# Extracts patient ID from longID
getID <- function(longID) {
  # longID = "Helsley0001_MX780438_posLIPIDS_5-005 Peak height"
  str_split_i(longID, "_|-", 4)
}

# Creates SE with central assay (feature x sample) w/ peak heights
# colData contains denovo and other feature metadata
# rowData contains sample metadata such as patient ID
makeSE <- function(dataset, metadata) {
  # dataset = negHILIC
  dataset_intensities <- dataset$sample_intensities
  
  dataset_ID <- getID(names(dataset_intensities))
  
  dataset_tibble <- tibble(intensityID = names(dataset_intensities), extractedID = dataset_ID)
  
  dataset_metadata <- left_join(dataset_tibble, metadata, by=c("extractedID" = "Sample Label"))
  
  dataset_identites <- tibble(denovo = dataset$denovo, dbsearch = dataset$dbsearch)
  
  se_dataset <- SummarizedExperiment(assays = SimpleList(abundance = dataset_intensities |> as.matrix()),
                                      rowData=dataset_identites,
                                      colData=dataset_metadata)
  return(se_dataset)
}

getColData <- function(se_object) {
  # se_object = se_negHILIC
  se_colData = colData(se_object) |>
    as_tibble()
  return(se_colData)
}

# Load data ----
## Metadata ----
metadata <- readxl::read_xlsx("data/helsley_sample_list.xlsx")
metadata$`Sample Label` <- as.character(metadata$`Sample Label`)

## negHILIC ----
negHILIC <- fromJSON("data/negHILIC/run_aggregate.json") %>%
  as_tibble()

se_negHILIC <- makeSE(negHILIC, metadata)
se_negHILIC_colData <- getColData(se_negHILIC)

## negLIPIDS ----
negLIPIDS <- fromJSON("data/negLIPIDS/run_aggregate.json") %>%
  as_tibble()

se_negLIPIDS <- makeSE(negLIPIDS, metadata)

## posHILIC ----
posHILIC <- fromJSON("data/posHILIC/run_aggregate.json") %>%
  as_tibble()

se_posHILIC <- makeSE(posHILIC, metadata)

## posLIPIDS ----
posLIPIDS <- fromJSON("data/posLIPIDS/run_aggregate.json") %>%
  as_tibble()

se_posLIPIDS <- makeSE(posLIPIDS, metadata)


## Final Aggregate (not needed now) ----
finalAggregate <- fromJSON("data/sirius-predictions_final-aggregate-info.json") %>%
  enframe(name = "id_finalAggregate", value = "Pathway Annotations")


# Normalization ----
counts_negHILIC = assays(se_negHILIC)$abundance |>
  as_tibble(rownames = "Feature_ID") |>
  tidyr::pivot_longer(-"Feature_ID", names_to = "sample_IDs", values_to = "value")

# Normalization box plot; log 10 of peak heights for all 1033 features
ggplot(counts_negHILIC, aes(x=log10(value), y=sample_IDs)) +
  geom_boxplot() 

# function (should move to top): Median normalization (vals/median per sample) w/ 0s removed (0 to na)
normalize_se = function(se_object) {
  counts_se = assays(se_object)$abundance
  counts_se[counts_se == 0] = NA
  medians = matrixStats::colMedians(counts_se, na.rm = TRUE)
  mediansMatrix = matrix(medians, nrow=nrow(counts_se), ncol=ncol(counts_se), byrow = TRUE)
  normalizedMatrix = counts_se/mediansMatrix
  assays(se_object)$normalized = normalizedMatrix
  return(se_object)
}

se_negHILIC = normalize_se(se_negHILIC)

# PCA ----
# function: PCA with prcomp, na to 0
run_pca = function(se_object) {
  # se_object = se_negHILIC
  counts = assays(se_object)$normalized
  counts[is.na(counts)] = 0
  pca_counts = prcomp(x=t(log1p(counts)), scale. = FALSE)
  scores = pca_counts$x |>
    as_tibble()
  metadata_pca = getColData(se_object) 
  scores = cbind(scores, metadata_pca)
  return(scores)
}


negHILIC_metadata = getColData(se_negHILIC)
patient_negHILIC_index = !is.na(negHILIC_metadata$species)
se_patient_negHILIC = se_negHILIC[, patient_negHILIC_index]

patient_negHILIC_scores = run_pca(se_patient_negHILIC)

ggplot(patient_negHILIC_scores, aes(x = PC1, y = PC2, color = treatment)) +
  geom_point(size = 3)

colSums(is.na(assays(se_patient_negHILIC)$normalized))

# Correlation (and Heatmaps) ----
# Calculate correlation vs other members of group, use 1.5 iqr for outliers
# To do: extract the normalized assays, preform icikendalltau, producing 17x17 matrices in data_cor
# Create median ICI within class, and sort by group
# Outlier detection within class
# Return list of outliers

# Runs ICI on the normalized assays; Kendall Tau is (concordant pairs - discordant pairs)/(total pairs)
data_cor = ICIKendallTau::ici_kendalltau(assays(se_negHILIC)$normalized)

# Creating visqc_heatmap
data_legend = generate_group_colors(2)
names(data_legend) = c("grp1", "grp2")
row_data = sample_info[, "class", drop = FALSE]
row_annotation = list(class = data_legend)

library(viridis)
suppressPackageStartupMessages(library(circlize))
colormap = colorRamp2(seq(0.3, 1, length.out = 50), viridis::viridis(50))

visqc_heatmap(data_cor$cor, colormap, "Correlation", row_color_data = row_data,
              row_color_list = row_annotation, col_color_data = row_data,
              col_color_list = row_annotation, row_order = data_order$indices,
              column_order = data_order$indices)

# Median correlation by group
# Subset existing data_cor$cor to the 17 patient samples
patient_cor = data_cor$cor[patient_negHILIC_index, patient_negHILIC_index]
patient_classes = se_negHILIC_colData$treatment[patient_negHILIC_index]

# Shorten the long filename IDs to extractedID (e.g., "005") so plot labels are readable
rownames(patient_cor) = se_negHILIC_colData$extractedID[patient_negHILIC_index]
colnames(patient_cor) = se_negHILIC_colData$extractedID[patient_negHILIC_index]

# Calculate median ICI correlation within each treatment group
data_medcor = visualizationQualityControl::median_correlations(
  patient_cor,
  patient_classes
)

# 1.5 iqr outliers within each treatment group
data_medcor = data_medcor |>
  dplyr::group_by(sample_class) |>
  dplyr::mutate(
    q1 = quantile(med_cor, 0.25),
    iqr = IQR(med_cor),
    is_outlier = med_cor < (q1 - 1.5 * iqr)
  ) |>
  dplyr::ungroup()

ggplot(data_medcor, aes(x = sample_class, y = med_cor, color = sample_class, group = sample_class)) +
  geom_sina(aes(shape = is_outlier), size = 3, maxwidth = 0.2, seed = 43) +
  ggrepel::geom_text_repel(
    aes(label = sample_id),
    stat = "sina",
    maxwidth = 0.2,
    seed = 43,
    show.legend = FALSE
  ) +
  scale_color_manual(values = c("#D55E00", "#0072B2"), name = "Sample Group") +
  scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 17), name = "Outliers") +
  labs(
    title = "Median Sample Correlation",
    x = "Treatment Group",
    y = "Median ICI Kendall-tau Correlation"
  ) +
  theme_minimal()


