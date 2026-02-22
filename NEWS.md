# News

## recoRdseq 2.0.0

### Breaking changes

* All functions now operate on a `SummarizedExperiment` object throughout the
  entire workflow. The previous matrix-in / matrix-out interface for
  `recoRdseq.transform()` is retained for backward compatibility but the
  `SummarizedExperiment` pathway is now preferred.

### New features

* **`recoRdseq.input()`** accepts a directory path and auto-discovers
  `genomeCounts.txt`, `metaData.txt`, and `summaryStats.txt`.
* **`recoRdseq.transform()`** adds two new normalization strategies:
  RT-Cas1 (`"rtcas1"`) and Cas2 (`"cas2"`) plasmid-feature normalization.
* **`recoRdseq.DE()`** adds a bespoke Wilcoxon rank-sum test
  (`de_methods = "wilcoxon"`) with a sparse-group exclusion criterion controlled by
  `wilcoxon_exclude_percentile`.
* **`recoRdseq.plot()`** gains UMAP (`"umap"`) and volcano (`"volcano"`) plot
  types. All plots use the Nature Publishing Group (NPG) color palette and a
  `theme_bw`-based publication-ready theme.
* **`recoRdseq.filterDEG()`** now accepts a full `SummarizedExperiment`
  directly via `recoRdseq.filterDEG(rec, de_method = "DESeq2", ...)`.
* New helper **`recoRdseq.saveDEG()`** saves DEG lists to CSV/TXT without
  quotes or row numbers.
* New helper **`recoRdseq.savePlots()`** saves recoRdseq plot objects as PDFs.
* DE results are now stored in both `rowData` and `S4Vectors::metadata()` of
  the `SummarizedExperiment` for maximum interoperability.
* A Kolmogorov-Smirnov diagnostic is computed after normalization and a
  warning is issued when any group pair exceeds KS statistic 0.25.

### Bug fixes and improvements

* `recoRdseq.preprocess()` now correctly handles mismatched sample names
  across inputs.
* Outlier detection (`outlier_z_threshold`) is now applied per replicate group, not
  globally.
* All `1:n` patterns replaced with `seq_len()` / `seq()` for safe iteration.
* Loop variable `c` (which shadowed `base::c()`) renamed to `lvl_idx` in the
  multi-group DESeq2 loop.
* `signif` column name in the volcano data frame renamed to `sig_label` to
  avoid shadowing `base::signif()`.
* `mean()` calls in outlier detection now pass `na.rm = TRUE`.

---

## recoRdseq 1.0.0

* Initial release.
