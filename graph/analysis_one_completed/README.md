# PCA and ICI sample-similarity heatmaps

Run from the project directory in R:

```r
source("src/analysis_one_completed.R")
```

This completed copy of `src/analysis_one.R` uses the same processing for
negHILIC, negLIPIDS, posHILIC and posLIPIDS. Each mode has its own output folder.
The aggregate JSON inputs are analyzed as supplied; aggregate entries are not
assumed to be unique compounds.

## Code logic

1. Load each mode's `run_aggregate.json` into a SummarizedExperiment, with features
   in rows and injections in columns. Match the specimen number in each biological
   sample's filename suffix to `Sample Label` in the Excel sheet. The acquisition
   order differs across modes, so the Helsley number is not a specimen identifier.
   Save the resulting metadata, including blanks/QCs and normalization factors.
2. For each column independently, replace zero with NA in a working matrix and
   divide positive intensities by that column's positive-intensity median. The
   original abundance assay retains its zeros. Select biological samples for
   PCA, and biological samples plus pooled QCs for heatmaps. Exclude blanks from both.
3. For PCA only, fill nondetections with zero and apply `log1p`, following the
   original script. Remove features constant across biological samples, transpose
   to samples by features, and run centered PCA without unit-variance scaling.
   Axis labels report the percentage of total variance explained. Color indicates
   treatment, shape indicates patient, labels are specimen IDs, and grey lines
   connect samples from the same patient. These lines show pairing rather than
   trajectories or fitted treatment effects.
4. For heatmaps, retain NA values and features observed in at least two included
   samples (biological or pooled QC). Run ICIKendallTau on the full aggregate matrix with explicit missing
   codes and global perspective. Order both axes numerically from S1 through S17,
   then append PoolQC1, PoolQC2 and PoolQC3 in acquisition order on both axes.
   Clustering is disabled so the requested order is retained. Annotate treatment
   and patient, marking pooled QCs explicitly rather than assigning them biological
   metadata. The sample-order CSV links these short labels to original injection
   names. Including QCs recomputes ICI using all 20 columns; with global perspective,
   biological-pair correlations can change from the earlier 17-column analysis.
   Positive median normalization preserves within-column
   ranks; ICI is a rank-based sample-similarity calculation.
   Display limits are 0.3–1 for both HILIC modes and 0.4–1 for both lipid modes,
   with white at the scale midpoint. These narrower ranges increase visual
   contrast while retaining every correlation value. Edit `heatmap_limits` near
   the top of the script to adjust them. Each folder's `heatmap_color_scale.csv`
   records the display limits and observed off-diagonal range. Colors are directly
   comparable within each assay family; across families, consult the legends.
5. Save PNG and PDF plots, PCA scores/loadings/variance/model, ICI scaled and raw
   correlations/completeness/theoretical maxima/results, feature IDs, and heatmap
   sample order. `analysis_summary.csv` records feature counts and PC1/PC2 variance;
   `sessionInfo.txt` records the R environment. Feature IDs combine mode and the
   aggregate row index, so repeated masses remain distinguishable.

## Interpretation

These plots are exploratory. PCA zero filling can make missingness contribute to
separation. Inspect `ici_completeness.csv` alongside the scaled ICI heatmap.
No additional blank/QC screening or automatic sample exclusions are applied.
There are eight patients and 17 tissue samples: patient 6 has two normal-adjacent
samples (11 and 12) both marked replicate `s11`; both are retained and labelled.
The meaning of that duplication and the construction of the supplied aggregates
still require confirmation. No differential-abundance tests are performed here.
