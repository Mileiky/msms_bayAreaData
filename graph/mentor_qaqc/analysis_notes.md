# Initial findings from the mentor-directed reanalysis

All ten parent exports and four supplied annotated aggregates were analyzed separately. All input rows were used for ICI.

The full-parent within-class correlations are lower than those in the annotation-selected aggregates. This demonstrates why the earlier aggregate-only heatmaps did not describe all measured features. The table below uses parent pass A as an illustration; the other passes remain separate in the result folders.

| Mode | Class | Parent A median pairwise ICI | Aggregate median pairwise ICI |
|---|---|---:|---:|
| negHILIC | Pooled | 0.443 | 0.866 |
| negHILIC | Non-Cancerous | 0.363 | 0.631 |
| negHILIC | Tumor | 0.361 | 0.612 |
| negLIPIDS | Pooled | 0.624 | 0.931 |
| negLIPIDS | Non-Cancerous | 0.475 | 0.770 |
| negLIPIDS | Tumor | 0.499 | 0.773 |
| posHILIC | Pooled | 0.403 | 0.859 |
| posHILIC | Non-Cancerous | 0.361 | 0.611 |
| posHILIC | Tumor | 0.371 | 0.609 |
| posLIPIDS | Pooled | 0.555 | 0.816 |
| posLIPIDS | Non-Cancerous | 0.469 | 0.740 |
| posLIPIDS | Tumor | 0.483 | 0.714 |

These are medians of unique within-class pairs, distinct from the per-sample median-correlation plots. They are descriptive, not acceptance thresholds. Every diagonal is excluded. With three pooled QCs, only three unique QC pairs are available.

Full-parent biological correlations frequently fall below 0.5. The displayed viridis limits therefore expand below 0.5 instead of clipping the values. Biological-only heatmaps provide a clearer companion to the all-sample heatmaps, where blanks expand the range further.

All-sample PCA and biological-only PCA were fitted separately. The earlier median-normalization/log1p convention was retained, including individual blank normalization, and missingness can influence PCA separation.

The original Windows ICIKendallTau 1.2.21 engine fails the large reverse-order test. Corrected global calculations use 64-bit counts and long-double products; validation against brute force and safe-size installed-package calculations is supplied. No p-value-based sample decisions or sample exclusions were made.
