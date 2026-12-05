# Mentor-directed QA/QC reanalysis

This directory contains independent analyses of all ten parent-table exports
(A–D processing passes within four acquisition modes) and the four supplied
annotated aggregates as comparisons. Passes are not additional biological replicates.
All input feature rows are used for correlations, with no sampling, annotation
filter, prevalence filter, or blank subtraction. See input_manifest.csv for input
paths, SHA-256 checksums, feature counts, and all-zero-row counts.

## Figures in each mode/pass folder

- heatmap_all_samples_numeric / clustered: all 23 injections, four sample classes.
- heatmap_biological_only_numeric / clustered: the biological submatrix of the same
  correlation calculation, useful for inspecting tissue groups independently of blanks.
- completeness: fraction of jointly positive features for each pair, numeric order.
- median_within_class_ici: per-sample median ICI against other members of its class,
  excluding the diagonal. Median values are descriptive, not sample exclusion rules.
- pca_all_samples: a PCA fitted to the 23 injections.
- pca_biological_only: a separately fitted PCA of the 17 tissue samples.

Every figure is saved as PNG and PDF. Matrices, sample annotations, PCA models,
scores, loadings, variance fractions, normalization medians, dendrogram leaf orders,
and correlation summaries are retained alongside the figures. Root-level summaries
combine all mode/pass results. The PNG-only ZIP is ../mentor_qaqc_pngs.zip.

## Display and processing choices

Class labels are Blank, Pooled, Non-Cancerous, and Tumor. Non-Cancerous maps to the
spreadsheet's **normal-adjacent tissue**, not healthy-donor tissue. Patient identity
is also annotated. Numeric heatmaps order S1–S17, PoolQC1–3, then Blank1–3;
clustered heatmaps use average linkage on 1 minus ICI without class information.
The same dendrogram orders both axes; no class-driven split/order is imposed.

Viridis uses 0.5–1 where the data permit it. The lower bound expands downwards to
include all off-diagonal values (particularly blanks). Limits are shared across
passes and aggregate comparisons within each acquisition mode and display subset.
All-sample and biological-only figures may have different ranges; consult legends
and heatmap_scales.csv. No values are silently clipped to 0.5.

Correlations use raw peak heights; zeros are treated as nondetections tied below
all positive values, following global ICI-Kt. Monotonic positive-median scaling
and log1p do not change within-column ranks. Entirely zero features are retained,
because global ICI explicitly considers shared missingness.

PCA divides each injection by its median positive intensity, applies log1p
(preserving zero as zero), and uses centered, unscaled prcomp. Only features
constant within the fitted subset are omitted from PCA. Blanks are normalized
individually, so their small loading factors can affect apparent PCA position;
this is an exploratory diagnostic, not validated analytical correction. PCA
separation can reflect missingness, and all-sample versus biological-only axes
are from separate fits, not interchangeable coordinates.

## Full-feature computation and validation

Installed Windows ICIKendallTau 1.2.21 returned +1 for perfectly reversed vectors
of 121,306 features, instead of -1. This reproduces a count-overflow problem.
The official source uses a 32-bit discordance accumulator and integer products
in tie-count calculations. See engine_inspection.txt for the installed-function
inspection and test; the algorithm equations were checked against:
https://github.com/MoseleyBioinformaticsLab/ICIKendallTau/blob/main/src/kendallc.cpp

To retain all features, src/ici_global64.cpp independently implements the same
global tied-rank equations using a Fenwick tree, 64-bit pair counts, and
long-double products. For each pair:

```
raw = (Npairs - Xties - Yties + XYties - 2*discordant) /
      sqrt((Npairs-Xties)*(Npairs-Yties))
taumax = (Npairs - Xties - Yties + XYties) /
         sqrt((Npairs-Xties)*(Npairs-Yties))
completeness = jointly positive feature count / all input feature rows
```

Scaling matches ici_kendalltau(scale_max=TRUE, diag_good=FALSE): divide raw values
by the maximum taumax, including real diagonal comparisons. In this case the
divisor is one. P-values are not calculated or used by the corrected backend.
The backend passed brute-force tied/missing-pair comparisons and the full-size
reverse-order test. Each real dataset is additionally checked against the
installed package on its first at most 1,000 features at tolerance 1e-10. These
small inputs are solely engine validation: **every figure uses the full table**.
Per-dataset engine_validation.csv and the combined engine_validation.csv record
agreement, including raw/scaled correlation, taumax, and completeness.

## Reproduction

1. From the project directory, run `python3 src/prepare_mentor_qaqc.py` (requires g++).
2. In R with this project open, run `source('src/mentor_qaqc.R')`.
3. Run `python3 src/finalize_mentor_qaqc.py` to check outputs and create the PNG ZIP.

sessionInfo.txt records R dependencies. backend_checks.txt records independent
backend tests. Draft mentor correspondence is in mentor_response_draft.md.

## Interpretation limits

Earlier aggregation checks established annotation-only selection and averaging
of positive source heights while ignoring zeros. Full parent and annotated
aggregate plots therefore describe different feature populations. Their source
correspondence and averaging rules are documented in ../../analysis/aggregation_audit/.
The cause of between-pass quantification differences remains unresolved.

Do not treat treatment separation as a requirement for choosing preprocessing or
excluding samples. Three pooled QCs and three blanks have only two within-class
peers each. Patient 6 has two normal-adjacent samples (11 and 12), both marked
replicate s11; both are retained with patient annotations. Patient pairing and
nonindependence must be handled before inferential disease comparisons.
