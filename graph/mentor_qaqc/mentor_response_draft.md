Subject: Updated MS/MS QA/QC heatmaps and PCA

Hi [Mentor's name],

Thank you for the helpful suggestions. I have rerun the QA/QC and attached a
PNG-only archive with the updated figures, organized by acquisition mode and
processing pass.

The primary heatmaps now use all parent-table features, without random
subsampling. I analyzed A/B/C/D separately as repeated processing passes, rather
than treating them as additional biological samples. I also retained the four
annotated aggregate datasets as clearly labelled comparisons.

The heatmaps use viridis and annotate Blank, Pooled, Non-Cancerous (normal-adjacent),
and Tumor, along with patient identity. I included both the numeric sample-order
view and an unsupervised clustered view using average linkage on 1 minus ICI-Kt.
There are also biological-only heatmap views. Color ranges start at 0.5 where
possible, but extend lower when needed to show all values, especially for blanks;
the ranges are consistent across passes within each mode and display subset.
Many tissue-to-tissue correlations in the full parent tables are below 0.5,
so a fixed 0.5 minimum would hide substantial variation in these updated plots.

I added each sample's median ICI-Kt correlation with the other members of its own
sample/tissue class, excluding self-correlations, as well as pairwise completeness
plots. PCA is now fitted separately using all 23 injections and then the 17
biological samples, colored by the same sample/tissue classes. The PCA uses
positive-median normalization followed by log1p and centering without variance
scaling, consistent with the earlier exploratory analysis.

The full-feature calculation exposed an issue with my installed Windows
ICIKendallTau 1.2.21: a perfectly reversed 121,306-feature test returned +1 instead
of -1. To avoid subsampling, I used a separate 64-bit implementation of the same
global ICI equations, validated against brute-force examples, the large reverse
test, and the installed package on safe-size portions of every dataset. The
validation and implementation details are documented with the results. These
safe-size checks were only for validation; all plotted correlations use the full
feature tables.

I also investigated the large feature-count discrepancy. Each per-pass aggregate
retains only features represented in the exported de novo or database-search
annotation tables. The combined aggregates reproduce a mean of the positive
peak heights across linked passes, omitting zero heights. Although the per-pass
aggregates copy their parent heights exactly, the parent heights themselves
differ between passes in three modes. There are 37 feature/injection combinations
with a zero in one pass and a positive height in another. I therefore included
the full parent-table analyses so we can assess QA/QC without relying on the
annotation selection or this aggregation rule. The cause of the between-pass
quantification differences is still unresolved.

I have not excluded samples based on clustering or treated tissue separation as
an acceptance criterion. Patient 6 also has two normal-adjacent samples (11 and
12), both marked replicate s11 in the metadata, which needs clarification before
downstream paired testing.

Could we review the clustering and within-class correlations, and confirm the
upstream processing and intended aggregation rule before proceeding further?

Best,
Kyle
