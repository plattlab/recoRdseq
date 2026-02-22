# recoRdseq

`recoRdseq` is an R package for secondary analysis of Record-seq data.  
It is built around Bioconductor core classes (`SummarizedExperiment`, `S4Vectors`) and supports:

- standardized Record-seq input handling
- robust preprocessing and outlier detection
- multiple normalization and transformation strategies
- differential abundance analysis with `DESeq2`, `edgeR`, and a sparse-data-aware Wilcoxon workflow
- DEG filtering, export, and publication-ready plotting

Package metadata:

- Version: `2.0.0`
- Author: Tanmay Tanna ([ORCID: 0000-0002-1150-0188](https://orcid.org/0000-0002-1150-0188))
- Repository: <https://github.com/plattlab/recoRdseq>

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
  - plasmid counts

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

# 2) Preprocess (filter + outlier detection)
rec_pp <- recoRdseq.preprocess(
  rec,
  min_sample_counts = 1000,
  outlier_z_threshold = 3,
  group_by = "Condition",
  outlier_z_method = "median",
  outlier_side = "low",
  outlier_min_deficit_fraction = 0.25
)

# 3) Normalize/transform (with KS group comparison)
rec_norm <- recoRdseq.transform(
  rec_pp,
  method = "vst",
  normalize_by = "Condition"
)

# 4) DE
rec_de <- recoRdseq.DE(
  rec_norm,
  model_design = "~Condition",
  de_methods = c("DESeq2", "edgeR", "wilcoxon"),
  compare_by = "Condition",
  deseq2_test = "Wald"
)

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

Mathematically, for count matrix $C_{g i}$ (feature $g$, sample $i$), the per-sample
library size is:

$$
L_i = \sum_g C_{g i}.
$$

For a replicate group $r$:

- mean/SD standardization:

$$
z_i^{(\text{mean})} = \frac{L_i - \bar{L}_r}{s_r}
$$

where $\bar{L}_r$ and $s_r$ are the group mean and SD.

- median/MAD standardization:

$$
z_i^{(\text{median})} = \frac{L_i - \operatorname{median}(L_r)}{1.4826 \cdot \operatorname{MAD}(L_r)}.
$$

### Low-side default and the 25% deficit gate

Default behavior is low-side only (`outlier_side = "low"`).

A sample must satisfy both conditions to be removed:

1. it is low-z within its replicate group
2. it has enough absolute deficit relative to its group mean:

`deficit = (group_mean - sample_library_size) / group_mean`

and `deficit >= outlier_min_deficit_fraction`

Default: `outlier_min_deficit_fraction = 0.25` (the 25% deficit rule).

Using notation, define threshold $z_{\max} = \texttt{outlier\_z\_threshold}$ and
$\delta = \texttt{outlier\_min\_deficit\_fraction}$.

Low-side candidate rule:

$$
z_i < -\left|z_{\max}\right|.
$$

Deficit gate:

$$
d_i = \frac{\mu_r - L_i}{\mu_r}, \quad \mu_r = \operatorname{mean}(L_r), \quad
\text{remove only if } d_i \ge \delta.
$$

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

- `"vst"` (default): DESeq2 variance stabilizing transformation (`blind = FALSE`)
- `"rlog"`: DESeq2 regularized log (`blind = FALSE`)
- `"sizeFactorNorm"`: DESeq2 normalized counts (`normTransform`)
- `"tmm"`: edgeR TMM normalization + log2
- `"totalCount"`: median-scaled library-size normalization + log2
- `"thinCounts"`: edgeR thinning to minimum library size + log2
- `"log2"`: direct log2(count + 1)
- `"rtcas1"` / `"cas2"`: plasmid feature-normalized scaling + log2

Selected method formulas (where appropriate):

- direct log transform:

$$
T_{g i} = \log_2(C_{g i} + 1)
$$

- total-count normalization (`totalCount`), with $L_i = \sum_g C_{g i}$ and
$\tilde{L} = \operatorname{median}_i(L_i)$:

$$
\widetilde{C}_{g i} = \frac{C_{g i}}{L_i}\,\tilde{L}, \qquad
T_{g i} = \log_2(\widetilde{C}_{g i} + 1)
$$

- RT-Cas feature normalization (`rtcas1`/`cas2`), where $P_i$ is the matched
plasmid feature count and $\tilde{P} = \operatorname{median}_i(P_i)$:

$$
\widetilde{C}_{g i} = \frac{C_{g i}}{P_i}\,\tilde{P}, \qquad
T_{g i} = \log_2(\widetilde{C}_{g i} + 1)
$$

### Group-aware normalization context (`normalize_by`)

`normalize_by` has two roles:

1. For DESeq2-based transforms (`vst`, `rlog`, `sizeFactorNorm`), it defines the design term (`~normalize_by`) if metadata are available.
2. It defines the grouping column used for KS distribution comparisons (below).

If `normalize_by = NULL`, the first metadata column is used.

### KS-based distribution comparison (important)

After transformation, `recoRdseq.transform()` runs a KS diagnostic by group.

For each pair of groups:

1. summarize each gene within each group using the group median across samples
2. obtain two vectors (one per group)
3. run `ks.test()` between those vectors
4. if `D > 0.25`, emit a warning

For group pair $(a,b)$, let:

$$
m_{g,a} = \operatorname{median}_{i \in a}(T_{g i}), \qquad
m_{g,b} = \operatorname{median}_{i \in b}(T_{g i})
$$

and empirical CDFs $F_a(x), F_b(x)$ from vectors $\{m_{g,a}\}_g$ and
$\{m_{g,b}\}_g$. The KS statistic is:

$$
D_{a b} = \sup_x \left|F_a(x) - F_b(x)\right|.
$$

A warning is emitted when $D_{a b} > 0.25$.

Warning format:

`KS statistic > 0.25 between groups after normalization (<method>): groupA vs groupB: 0.xxx`

Interpretation:

- low D suggests stronger distributional comparability
- high D suggests residual distribution shifts after normalization/transformation

Important: this is a QC warning, not an automatic method switch.

### Why KS warnings may not appear

Common reasons:

- all pairwise KS statistics are `<= 0.25`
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
- LRT mode performs omnibus testing against `lrt_reduced_model`
- with multi-level factors, the first level is used as reference for reported pairwise contrasts
- test strategy is explicitly user-controlled through `deseq2_test` (no automatic Wald/LRT switching)
- character covariates in metadata are converted to factors before model fitting

DESeq2 GLM (conceptual form):

$$
K_{g i} \sim \operatorname{NB}(\mu_{g i}, \alpha_g), \qquad
\mu_{g i} = s_i q_{g i}, \qquad
\log(q_{g i}) = x_i^\top \beta_g
$$

where $s_i$ is the sample size factor, $x_i$ is the design row for sample $i$,
and $\beta_g$ are gene-specific coefficients.

Test statistics:

- Wald mode tests coefficient-level nulls such as
$H_0: \beta_{g,j}=0$ using

$$
W_{g,j} = \frac{\hat{\beta}_{g,j}}{\operatorname{SE}(\hat{\beta}_{g,j})}
$$

- LRT mode compares full vs reduced models:

$$
\Lambda_g = 2\,\big(\ell_g^{\text{full}} - \ell_g^{\text{reduced}}\big).
$$

### edgeR strategy

- Uses `glmQLFit` + `glmQLFTest`
- TMM factor estimation uses `TMMwzp` in the current implementation
- `edger_coefficient` allows explicit coefficient selection

Conceptually, edgeR also uses a negative-binomial GLM with empirical-Bayes
dispersion/QL moderation; inference is performed by quasi-likelihood F-tests
for selected coefficients.

### Wilcoxon strategy (especially for non-comparable distributions)

The Wilcoxon path is explicitly tailored for sparse Record-seq style data.

Key properties:

- Requires exactly 2 groups in `compare_by` (or fallback group column).
- Operates on the `genomeCounts` assay and applies its own internal normalization.
- Performs internal normalization before testing:
  - primary: DESeq2 size factors (`type = "poscounts"`)
  - fallback: total-count median scaling if size-factor estimation fails
- Computes per-gene log2 fold change from group medians (with pseudocount).
- Implements sparse-group exclusion logic:
  - excludes genes all-zero in both groups
  - identifies the globally sparser group (higher zero fraction)
  - among genes zero only in sparse group, excludes those with low median in the other group according to `wilcoxon_exclude_percentile`

Output includes:

- `excluded` (logical)
- `exclude_reason`
- `p.value`, `padj`, `log2FoldChange`

Wilcoxon log2 fold-change used in output:

$$
\log_2\mathrm{FC}_g =
\log_2\big(\operatorname{median}_{i \in G_2}(\widetilde{C}_{g i}) + c\big) -
\log_2\big(\operatorname{median}_{i \in G_1}(\widetilde{C}_{g i}) + c\big)
$$

with default pseudocount $c=0.5$.

Multiple testing uses Benjamini-Hochberg FDR adjustment on the tested
Wilcoxon p-values.

### Recommended DE decision workflow

When KS diagnostics indicate groups remain poorly aligned after normalization/transformation:

1. run Wilcoxon (`de_methods = "wilcoxon"`) for robust rank-based inference in sparse settings
2. optionally run `DESeq2` and/or `edgeR` in parallel for comparison
3. combine DEG calls via `recoRdseq.filterDEG()`:
   - default `intersect` for high confidence
   - `union` for sensitivity

Example:

```r
rec_de <- recoRdseq.DE(
  rec_norm,
  model_design = "~Condition",
  de_methods = c("wilcoxon", "DESeq2"),
  compare_by = "Condition",
  wilcoxon_exclude_percentile = 50
)

deg_intersect <- recoRdseq.filterDEG(rec_de, max_adjusted_p_value = 0.05)
deg_union <- recoRdseq.filterDEG(
  rec_de,
  combine_methods = "union",
  max_adjusted_p_value = 0.05
)
```

## Plotting Options

There are two plotting APIs:

1. split dedicated plotting functions (recommended for readability)
2. unified wrapper `recoRdseq.plot()` (legacy-all-in-one style)

### 1) Dedicated plotting functions

#### `recoRdseq.plotStats()`

Group-level summary bars for sample-level metrics.

- Bars: mean per group
- Error bars: thin SE bars
- Points: individual samples
- Supports multiple metrics via `bar_value`
- Supports multi-facet grouping via multiple `color_by` columns

For each group $g$, bars display the sample mean
$\bar{y}_g = \frac{1}{n_g}\sum_{i \in g} y_i$ and thin error bars display
standard error:

$$
\operatorname{SE}_g = \frac{s_g}{\sqrt{n_g}}
$$

where $s_g$ is the within-group sample SD.

```r
p_stats <- recoRdseq.plotStats(
  rec_de,
  color_by = "Condition",
  bar_value = c("genomeCounts", "identifiedSpacers")
)
```

#### `recoRdseq.plotFeatures()`

Feature-level distributions by group.

- Boxplots per group
- Jittered points for individual samples
- Multiple features can be faceted
- Uses normalized/transformed counts by default (`normCounts` if present)
- Override assay with `feature_data_assay`

```r
features <- c("geneA", "geneB", "geneC")
p_features <- recoRdseq.plotFeatures(
  rec_de,
  feature_ids = features,
  color_by = "Condition",
  feature_data_assay = "normCounts"  # default behavior if available
)
```

#### `recoRdseq.plotPCA()`

- PCA of selected assay (`data_assay`)
- `top_variable_features` prefiltering option
- supports faceting via multiple `color_by`

Axis labels report explained variance:

$$
\%\operatorname{Var}(\mathrm{PC}_k) =
100 \times \frac{\lambda_k}{\sum_j \lambda_j}
$$

where $\lambda_k$ is the variance (eigenvalue) of component $k$.

```r
p_pca <- recoRdseq.plotPCA(rec_de, color_by = "Condition", top_variable_features = 400)
```

#### `recoRdseq.plotUMAP()`

- UMAP of selected assay (`data_assay`)
- `top_variable_features` prefiltering option
- Seurat-style axis arrows (`UMAP1`, `UMAP2`) at bottom-left

```r
p_umap <- recoRdseq.plotUMAP(rec_de, color_by = "Condition", top_variable_features = 400)
```

#### `recoRdseq.plotHeatmap()`

- clustered heatmap using selected assay (`data_assay`)
- feature source options:
  - `top_variable`
  - `deg` (from `recoRdseq.filterDEG`)
  - `custom`
- supports:
  - `heatmap_de_methods`
  - `heatmap_combine_methods` (`intersect` / `union`)
  - `heatmap_max_adjusted_p_value`
  - `heatmap_top_n`
  - `heatmap_n_features`

When `scale = "row"` (default in plotting), each feature row is standardized
across samples as:

$$
z_{g i} = \frac{x_{g i} - \bar{x}_g}{s_g}.
$$

```r
p_heatmap <- recoRdseq.plotHeatmap(
  rec_de,
  color_by = "Condition",
  heatmap_feature_source = "deg",
  heatmap_de_methods = c("DESeq2", "edgeR"),
  heatmap_combine_methods = "intersect",
  heatmap_max_adjusted_p_value = 0.05,
  heatmap_n_features = 30
)
```

### 2) Unified wrapper: `recoRdseq.plot()`

Still supported when you want several plot objects at once:

- `bar`, `feature_bar`, `pca`, `umap`, `heatmap`, `volcano`

Volcano plotting is currently available through this wrapper (`plot_types = "volcano"`).

Volcano axes and thresholds:

$$
x = \log_2\mathrm{FC}, \qquad y = -\log_{10}(\mathrm{padj})
$$

with decision thresholds
$\mathrm{padj} < \alpha$ and $\left|\log_2\mathrm{FC}\right| > \tau$.

```r
plots <- recoRdseq.plot(
  rec_de,
  plot_types = c("bar", "feature_bar", "pca", "umap", "heatmap", "volcano"),
  color_by = "Condition",
  feature_ids = c("geneA", "geneB"),
  volcano_de_method = "DESeq2"
)
```

## DEG Filtering and Export

### Filter DEGs

`recoRdseq.filterDEG()` defaults to intersection across available DE methods when given a `SummarizedExperiment`.

If $G_m$ is the DEG set from method $m$:

- default (intersection): $G = \bigcap_m G_m$
- optional union: $G = \bigcup_m G_m$

With p-value thresholding, a gene $g$ is retained by a method when:

$$
\mathrm{padj}_g < \alpha
$$

where $\alpha = \texttt{max\_adjusted\_p\_value}$.

```r
deg_default <- recoRdseq.filterDEG(rec_de, max_adjusted_p_value = 0.05)
deg_union <- recoRdseq.filterDEG(rec_de, combine_methods = "union", max_adjusted_p_value = 0.05)
```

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
