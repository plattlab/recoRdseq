# recoRdseq

`recoRdseq` is an R package for secondary analysis of Record-seq data.  
It is built around Bioconductor core classes (`SummarizedExperiment`, `S4Vectors`) and supports:

- standardized Record-seq input handling
- robust preprocessing and outlier detection
- multiple normalization and transformation strategies
- differential abundance analysis with
  [DESeq2](https://bioconductor.org/packages/DESeq2/),
  [edgeR](https://bioconductor.org/packages/edgeR/), and a sparse-data-aware
  Wilcoxon workflow
- DEG filtering, export, and publication-ready plotting

Package metadata:

- Version: `2.0.0`
- Author: Tanmay Tanna ([ORCID: 0000-0002-1150-0188](https://orcid.org/0000-0002-1150-0188))
- Repository: [plattlab/recoRdseq](https://github.com/plattlab/recoRdseq)

## Table of Contents

1. [Installation](#installation)
2. [Data Model and Input Requirements](#data-model-and-input-requirements)
3. [Minimal End-to-End Workflow](#minimal-end-to-end-workflow)
4. [Outlier Detection Approach](#outlier-detection-approach)
5. [Normalization and Transformation Strategies](#normalization-and-transformation-strategies)
6. [Differential Abundance (DE) Strategies](#differential-abundance-de-strategies)
7. [Plotting Options](#plotting-options)
8. [DEG Filtering and Export](#deg-filtering-and-export)
9. [Practical Recommendations](#practical-recommendations)
10. [Session and Citation](#session-and-citation)

## Installation

### Install dependencies (if needed)

```r
install.packages(c("remotes"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")

BiocManager::install(c(
  "SummarizedExperiment",
  "S4Vectors",
  "DESeq2",
  "edgeR",
  "matrixStats"
))

install.packages(c("ggplot2", "pheatmap"))
# Optional:
install.packages(c("umap", "ggrepel"))
BiocManager::install("apeglm")
```

### Install `recoRdseq`

From GitHub:

```r
remotes::install_github("plattlab/recoRdseq")
```

From local clone:

```r
remotes::install_local("/path/to/recoRdseq")
```

## Data Model and Input Requirements

`recoRdseq` uses a `SummarizedExperiment` as the central container.

Key assays and stored results:

- assays:
  - `genomeCounts`: raw genome/spacer counts (required)
  - `normCounts`: normalized/transformed counts (added by `recoRdseq.transform()`)
  - `plasmidCounts`: optional (added by `recoRdseq.input()` when provided; also stored in
    `S4Vectors::metadata(rec)$plasmidCounts`, and added as an assay only when its feature rows match `genomeCounts`)
- preprocessing/QC decisions are stored in `S4Vectors::metadata(rec)` (for example `outliers`,
  `outlier_group_by`, and `outlier_detection`)
- DE result tables are stored in `S4Vectors::metadata(rec)` (always) and in `rowData(rec)` when possible under:
  - `DESeq2_results`
  - `edgeR_results`
  - `wilcoxon_results`

Expected inputs:

- Genome counts matrix (`genomeCounts.txt` style):
  - rows = features (genes/spacers)
  - columns = samples
  - optional annotation columns in the count file: `Chr`, `Start`, `End`, `Strand`, `Length`
- Sample metadata table:
  - one row per sample
  - row names must match sample column names in counts
- Optional:
  - sample summary statistics
  - plasmid counts (needed for `method = "rtcas1"` / `"cas2"` normalization)

`recoRdseq.input()` accepts either explicit file paths or an input directory. When given a directory it
auto-discovers standard filenames including:

- genome counts: `genomeCounts.txt`, `genomeCounts.tsv`, `genome_counts.txt`, `genome_counts.tsv`
- metadata: `metaData.txt`, `metadata.txt`, `meta_data.txt`
- summary stats: `summaryStats.txt`, `summary_stats.txt` (optional)
- plasmid counts: `plasmidCounts.txt`, `plasmidCounts.tsv`, `plasmid_counts.txt`, `plasmid_counts.tsv` (optional)

Create the object:

```r
library(recoRdseq)

input_dir <- system.file("extdata", package = "recoRdseq")
rec <- recoRdseq.input(input_dir)
rec
```

## Minimal End-to-End Workflow

```r
library(recoRdseq)

input_dir <- system.file("extdata", package = "recoRdseq")

# 1) Input
rec <- recoRdseq.input(input_dir)
group_col <- colnames(as.data.frame(SummarizedExperiment::colData(rec)))[1]

# 2) Preprocess (filter + outlier detection)
rec_pp <- recoRdseq.preprocess(
  rec,
  min_sample_counts = 1000,
  outlier_z_threshold = 3,
  group_by = group_col,
  outlier_z_method = "median",
  outlier_side = "low",
  outlier_min_deficit_fraction = 0.25
)

# 3) Normalize/transform (with KS group comparison)
rec_norm <- recoRdseq.transform(
  rec_pp,
  method = "rlog",
  normalize_by = group_col
)

# 4) DE
rec_de <- recoRdseq.DE(
  rec_norm,
  model_design = paste0("~", group_col),
  de_methods = c("DESeq2", "edgeR", "wilcoxon"),
  compare_by = group_col,
  deseq2_test = "Wald"
)

# Inspect per-method result tables
head(S4Vectors::metadata(rec_de)$wilcoxon_results)

# 5) DEG filtering (default combine: intersection)
deg <- recoRdseq.filterDEG(
  rec_de,
  max_adjusted_p_value = 0.05
)
```

## Outlier Detection Approach

Outlier detection is implemented in `recoRdseq.preprocess()` and is intentionally conservative for low-depth artifacts.

### Order of operations in preprocessing

`recoRdseq.preprocess()` performs the following steps in sequence:

1. Remove features with all-zero counts across all samples (always).
2. Optionally remove low-count features by percentile (`remove_low_count_feature_percent`).
3. Remove samples below `min_sample_counts` in any assay present.
4. Perform replicate-group-aware outlier detection on library size (`colSums(genomeCounts)`).

### Replicate groups (`group_by`)

Outlier detection is not performed globally; it is performed within replicate groups.

- If `group_by` is supplied: those metadata columns define replicate groups.
- If `group_by = NULL`: the package auto-selects non-numeric metadata columns with repeated values.
- If no usable grouping columns are found, outlier detection is effectively skipped.

### Z-score strategy

Within each replicate group (minimum size controlled by `min_samples_per_group`):

- compute library sizes
- standardize by either:
  - `outlier_z_method = "median"` (default; MAD-based, robust)
  - `outlier_z_method = "mean"` (mean/SD)

Candidate outliers are identified by `outlier_z_threshold`.

The modified (median/MAD) z-score used for robust outlier detection can be written as:

```text
L_i = sum_g C_{g,i}
z_i(median) = (L_i - median(L_r)) / (1.4826 * MAD(L_r))
```

This is less influenced by extreme values than mean/SD standardization.

### Low-side default and the 25% deficit gate

Default behavior is low-side only (`outlier_side = "low"`).

A sample must satisfy both conditions to be removed:

1. it is low-z within its replicate group
2. it has enough absolute deficit relative to its group mean:

`deficit = (group_mean - sample_library_size) / group_mean`

and `deficit >= outlier_min_deficit_fraction`

Default: `outlier_min_deficit_fraction = 0.25` (the 25% deficit rule).

Let `z_max = outlier_z_threshold` and `delta = outlier_min_deficit_fraction`.
The removal rule is:

```text
d_i = (mu_r - L_i) / mu_r
remove sample i only if:
  z_i < -|z_max|  and  d_i >= delta
```

where `mu_r` is the group mean library size.

This prevents mild low-z fluctuations from being removed unless they are meaningfully depleted.

### High-side handling

- `outlier_side = "low"`: only low-depth outliers can be removed
- `outlier_side = "both"`: high-depth outliers can also be removed

### Stored QC metadata

After preprocessing, outlier decisions are tracked in object metadata:

- `metadata(rec)$outliers`
- `metadata(rec)$outlier_group_by`
- `metadata(rec)$outlier_detection`

This records method, threshold, side, minimum replicates, and deficit fraction used.

## Normalization and Transformation Strategies

Use `recoRdseq.transform()`.

### Methods available

- `"rlog"` (default): DESeq2 regularized log (`blind = FALSE`)
- `"vst"`: DESeq2 variance stabilizing transformation (`blind = FALSE`)
- `"sizeFactorNorm"`: DESeq2 normalized counts (`normTransform`)
- `"tmm"`: edgeR TMM normalization + log2
- `"totalCount"`: median-scaled library-size normalization + log2
- `"thinCounts"`: edgeR thinning to minimum library size + log2
- `"log2"`: direct log2(count + 1)
- `"rtcas1"` / `"cas2"`: plasmid feature-normalized scaling + log2

Notes:
- `rlog` often gives strong normalization in sparse datasets, but it can be slow on large datasets.
- `vst` is typically faster and may be preferable at larger sample counts.
- `rlog` can produce negative transformed values, which may not suit downstream tools that require non-negative inputs.

### Group-aware normalization context (`normalize_by`)

`normalize_by` has two roles:

1. For DESeq2-based transforms (`vst`, `rlog`, `sizeFactorNorm`), it defines the design term (`~normalize_by`) if metadata are available.
2. It defines the grouping column used for KS distribution comparisons (below).

If `normalize_by = NULL`, the first metadata column is used.

### Distribution-similarity diagnostics (important)

After transformation, `recoRdseq.transform()` compares groups using two
complementary metrics computed from gene-level group medians:

- KS statistic: the maximum gap between the two empirical cumulative
  distribution functions (`max gap`)
- first-order Wasserstein distance (`L1` EMD): the mean absolute difference
  between the sorted median vectors (`average shift`)

For each pair of groups:

1. summarize each gene within each group using the group median across samples
2. obtain two vectors (one per group)
3. run `ks.test()` on those vectors
4. compute `mean(abs(sort(medians_A) - sort(medians_B)))`
5. emit a warning if `KS > 0.25` or `EMD > 0.3`

Implementation formula:

```text
m_{g,a} = median_{i in a}(T_{g,i})
m_{g,b} = median_{i in b}(T_{g,i})
D_ab    = sup_x |F_a(x) - F_b(x)|
EMD_ab  = mean(|sort(medians_a) - sort(medians_b)|)
warn if D_ab > 0.25 or EMD_ab > 0.3
```

where `F_a` and `F_b` are empirical CDFs of the gene-level median vectors.

Warning format:

`Distributional similarity warning after normalization (<method>): groupA vs groupB: KS=0.xxx (threshold=0.250), EMD=0.xxx (threshold=0.300)`

Interpretation:

- low KS and low EMD suggest strong distributional comparability
- high KS with modest EMD suggests a localized mismatch or tail effect
- modest KS with high EMD suggests a broad average shift across many genes
- because all `recoRdseq` normalization paths return log2-scale data,
  `EMD > 0.3` means the sorted group-median profiles differ by more than
  `2^0.3 ~= 1.23x` on average

Important: this is a QC warning, not an automatic method switch.

### Why distribution warnings may not appear

Common reasons:

- all pairwise comparisons satisfy `KS <= 0.25` and `EMD <= 0.3`
- grouping column has fewer than 2 effective groups after preprocessing
- warnings are suppressed in the R session/chunk

## Differential Abundance (DE) Strategies

Use `recoRdseq.DE()` with one or more methods:

- `"DESeq2"`
- `"edgeR"`
- `"wilcoxon"`
- or `"all"`

### DESeq2 strategy

Key parameters:

- `deseq2_test = "Wald"` (default) or `"LRT"`
- `model_design` for covariates
- `compare_by` for contrast variable
- `shrink_log2_fold_change = TRUE` uses `apeglm` when available

Behavior notes:

- Wald mode produces coefficient-level contrasts
- LRT mode compares two models (a full model and a simpler reduced model) and
  asks whether the dropped term(s) add meaningful signal for each gene
- with multi-level factors, the first level is used as reference for reported pairwise contrasts
- test strategy is explicitly user-controlled through `deseq2_test` (no automatic Wald/LRT switching)
- character covariates in metadata are converted to factors before model fitting

### edgeR strategy

- Uses `glmQLFit` + `glmQLFTest`
- TMM factor estimation uses `TMMwzp` in the current implementation
- `edger_coefficient` allows explicit coefficient selection

In practical terms, edgeR models count variability and tests whether groups
show consistent gene-level differences after accounting for library size and
mean-variance dependence.

### Wilcoxon strategy (when groups are distributionally mismatched)

In some Record-seq datasets, one condition is highly sparse (many more zeros
than the other condition). In these cases, negative-binomial model assumptions
may fit poorly, and variance-stabilizing transforms may still leave one group
with a visibly different distribution.

A practical indicator is the KS-based distribution warning from
`recoRdseq.transform()`. When this happens, `de_methods = "wilcoxon"` is often
the safer primary analysis because it is non-parametric (rank-based) and does
not assume a specific count distribution.

How Wilcoxon is implemented in `recoRdseq`:

- It uses the `genomeCounts` assay (not `normCounts`) and applies exclusion on
  raw counts first.
- Within each sample, genes are converted to percentile ranks. For exclusion,
  a gene's median rank across the non-sparse group is used.
- Normalization is then estimated on non-excluded genes using DESeq2 size
  factors with `type = "poscounts"`; if that fails, it falls back to
  total-count median scaling on non-excluded genes.
- It uses a single Wilcoxon strategy:
  - normalize counts after exclusion
  - convert each sample to within-sample ranks scaled to `[0, 1]` (lowest rank `0`, highest rank `1`)
  - run Wilcoxon rank-sum per feature across groups
  - calibrate p-values using shared sample-label permutations reused across all genes
    (`wilcoxon_n_permutations`, `wilcoxon_permutation_seed`)
- P-values are adjusted with Benjamini-Hochberg FDR.
- It reports log2 fold change from group medians with pseudocount `0.5`.
- It applies a sparsity-aware exclusion rule to reduce low-information noise:
  - genes that are all-zero in both groups are excluded
  - the globally sparser group is identified (higher zero fraction)
  - genes that are all-zero only in the sparse group are excluded when the
    median within-sample percentile rank in the non-sparse group is at or
    below `wilcoxon_exclude_percentile / 100` (default: `75` = 0.75)
  - genes in the top 15% median-rank band of the non-sparse group are retained
    as enrichment candidates, unless sparse-group detection is extremely
    shallow (`<= 20%` non-zero entries)

This exclusion rule keeps the test focused on genes with enough evidence of
potential differential abundance, instead of genes dominated by structural
sparsity.
The default of `75` is intentionally conservative to reduce low-information
calls and prioritize robust true hits in sparse datasets.

Wilcoxon log2 fold-change used in output:

```text
log2FC_g =
  log2( median_{i in G2}(C~_{g,i}) + c ) -
  log2( median_{i in G1}(C~_{g,i}) + c )
```

with default pseudocount `c = 0.5`.
Here, `G1` is the first group level and `G2` is the second group level (in the order they appear in `colData`);
positive values indicate higher median normalized counts in `G2`.

Output table includes `log2FoldChange`, `p.value.raw_wilcox` (standard `wilcox.test()` p-value on the
rank-transformed data), `p.value` (permutation-calibrated p-value),
`padj`, `excluded`, and `exclude_reason`, and is sorted by increasing `padj`.

Permutation calibration mode depends on sample size: when the number of unique labelings is small enough,
the implementation enumerates all possibilities exactly; otherwise it samples shared-label permutations.
This can be inspected via attributes on the Wilcoxon results table, for example:

```r
wilcoxon_results <- S4Vectors::metadata(rec_de)$wilcoxon_results
attr(wilcoxon_results, "wilcoxon_permutation_mode")
attr(wilcoxon_results, "wilcoxon_permutations_used")
```

### Recommended DE decision workflow

When KS diagnostics indicate groups remain poorly aligned after normalization/transformation:

1. run Wilcoxon (`de_methods = "wilcoxon"`) for robust rank-based inference in sparse settings
2. optionally run `DESeq2` and/or `edgeR` in parallel for comparison
3. combine DEG calls via `recoRdseq.filterDEG()`:
   - default `intersect` for high confidence
   - `union` for sensitivity

Example:

```r
group_col <- colnames(as.data.frame(SummarizedExperiment::colData(rec_norm)))[1]
rec_de <- recoRdseq.DE(
  rec_norm,
  model_design = paste0("~", group_col),
  de_methods = c("wilcoxon", "DESeq2"),
  compare_by = group_col,
  wilcoxon_exclude_percentile = 75,
  wilcoxon_n_permutations = 1000,
  wilcoxon_permutation_seed = 1
)

deg_intersect <- recoRdseq.filterDEG(rec_de, max_adjusted_p_value = 0.05)
deg_union <- recoRdseq.filterDEG(
  rec_de,
  combine_methods = "union",
  max_adjusted_p_value = 0.05
)
```

## Plotting Options

Plotting is available through dedicated functions and a unified wrapper.

Dedicated functions:

- `recoRdseq.plotStats()`
- `recoRdseq.plotFeatures()`
- `recoRdseq.plotPCA()`
- `recoRdseq.plotUMAP()`
- `recoRdseq.plotHeatmap()`

Unified wrapper:

- `recoRdseq.plot()` with `plot_types` (`"bar"`, `"pca"`, `"umap"`, `"feature_bar"`, `"heatmap"`, `"volcano"`)

Example (including a Wilcoxon volcano plot):

```r
group_col <- colnames(as.data.frame(SummarizedExperiment::colData(rec_de)))[1]
plots <- recoRdseq.plot(
  rec_de,
  plot_types = c("bar", "pca", "umap", "heatmap", "volcano"),
  color_by = group_col,
  volcano_de_method = "wilcoxon"
)
plots$volcano
```

## DEG Filtering and Export

### Filter DEGs

`recoRdseq.filterDEG()` defaults to intersection across available DE methods when given a `SummarizedExperiment`.

```r
deg_default <- recoRdseq.filterDEG(
  rec_de,
  max_adjusted_p_value = 0.05,
  min_abs_log2_fold_change = 1
)
deg_union <- recoRdseq.filterDEG(rec_de, combine_methods = "union", max_adjusted_p_value = 0.05)
```

`min_abs_log2_fold_change` uses `log2FoldChange` when available (DESeq2 and
Wilcoxon outputs) and `logFC` for edgeR outputs.

### Save DEG outputs

`recoRdseq.saveDEG()` can export:

- full DE table (default behavior with `SummarizedExperiment` input), plus DEG flag column
- plain DEG lists (`txt`/`csv`, no quotes, no numeric row indices)

If DESeq2 results are unavailable for full-table export, it falls back to first available method (`edgeR`, then `wilcoxon`).

```r
# Full table + DEG flag (default)
recoRdseq.saveDEG(rec_de, "DE_full_with_flag.csv", file_format = "csv")

# Save DEG vector
recoRdseq.saveDEG(deg_default, "deg_list.txt", file_format = "txt")
```

### Save plot objects

```r
recoRdseq.savePlots(
  list(stats = p_stats, features = p_features, pca = p_pca, umap = p_umap, heatmap = p_heatmap),
  output_dir = "recordseq_plots",
  filename_prefix = "recordseq"
)
```

## Practical Recommendations

1. Start with conservative preprocessing:
   - keep default low-side outlier removal and 25% deficit gate
2. Use `vst` or `rlog` for exploratory analyses and ordination.
3. Always inspect KS warnings as a distributional comparability signal.
4. If strong between-group distribution mismatch persists after transform:
   - prioritize or include Wilcoxon in DE strategy
5. Use DEG intersection across methods for high-confidence targets.
6. Use union only when sensitivity is preferred and follow up with stricter downstream validation.

## Session and Citation

For reproducibility in manuscripts/reports:

```r
sessionInfo()
```

If you use this package in published work, please cite `recoRdseq` and the underlying methods/packages (`DESeq2`, `edgeR`, `apeglm`, etc.).
