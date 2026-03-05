#' recoRdseq: Secondary Analysis of Record-Seq Data
#'
#' @description
#' The \pkg{recoRdseq} package provides a complete toolkit for secondary
#' analysis of Record-seq (Retron-Encoded Concatemeric Records of DNA) data,
#' covering the full workflow from count-matrix import to differential abundance
#' analysis and publication-ready visualization.
#'
#' All data are stored in a
#' \link[SummarizedExperiment:SummarizedExperiment-class]{SummarizedExperiment}
#' container,
#' keeping counts, metadata, normalization results, and DE results in one
#' tidy object throughout the analysis.
#'
#' @section Example data:
#' The bundled example dataset in \code{inst/extdata} is taken from day 7 of the
#' mouse diet experiment reported in Schmidt\*, Tanna\* et al.,
#' ``Noninvasive assessment of gut function using transcriptional recording
#' sentinel cells,'' \emph{Science} (2022),
#' \doi{10.1126/science.abm6038}.
#'
#' @section Main functions:
#' \describe{
#'   \item{\code{\link{recoRdseq.input}}}{
#'     Import genome count matrices, sample metadata, optional summary
#'     statistics, and optional plasmid counts into a
#' \link[SummarizedExperiment:SummarizedExperiment-class]{SummarizedExperiment}.}
#'   \item{\code{\link{recoRdseq.preprocess}}}{
#'     Filter low-count features and samples; detect and remove library-size
#'     outliers using a z-score criterion.}
#'   \item{\code{\link{recoRdseq.transform}}}{
#'     Normalize and/or transform counts (VST, rlog, TMM, total-count,
#'     size-factor, RT-Cas1, Cas2, log2, thinCounts).}
#'   \item{\code{\link{recoRdseq.DE}}}{
#'     Differential abundance analysis via DESeq2, edgeR, or a bespoke
#'     Wilcoxon rank-sum test adapted for sparse spacer-acquisition data,
#'     with explicit Wald/LRT control for DESeq2.}
#'   \item{\code{\link{recoRdseq.filterDEG}}}{
#'     Filter DE results by adjusted p-value threshold or top-n rank,
#' directly from a
#' \link[SummarizedExperiment:SummarizedExperiment-class]{SummarizedExperiment}
#' or a results table.}
#'   \item{\code{\link{recoRdseq.saveDEG}}}{
#'     Save DEG lists to CSV or TXT without quotes or row indices.}
#'   \item{\code{\link{recoRdseq.plot}}}{
#'     Generate publication-ready bar charts, PCA, UMAP, heatmaps, and
#'     volcano plots using a Nature-style NPG color palette.}
#'   \item{\code{\link{recoRdseq.savePlots}}}{
#'     Save one or more recoRdseq plot objects to PDF files.}
#' }
#'
#' @section Typical workflow:
#' \preformatted{
#' rec      <- recoRdseq.input(input_dir)
#' rec      <- recoRdseq.preprocess(rec)
#' rec      <- recoRdseq.transform(rec, method = "rlog")
#' rec      <- recoRdseq.DE(rec, de_methods = c("DESeq2", "edgeR"))
#' deg      <- recoRdseq.filterDEG(rec, max_adjusted_p_value = 0.05)
#' deg_union <- recoRdseq.filterDEG(rec, combine_methods = "union",
#'                                  max_adjusted_p_value = 0.05)
#' recoRdseq.saveDEG(rec, "DESeq2_full_with_flag.csv", file_format = "csv")
#' recoRdseq.saveDEG(deg, "DEG_list.txt", file_format = "txt")
#' plots    <- recoRdseq.plot(rec, plot_types = c("bar","pca","volcano"))
#' recoRdseq.savePlots(plots, output_dir = "plots", filename_prefix =
#' "recordseq")
#' }
#'
#' @author Tanmay Tanna \email{ttanna@ethz.ch}
#'
#' @name recoRdseq-package
#' @aliases recoRdseq
#' @keywords internal
#'
#' @importFrom SummarizedExperiment SummarizedExperiment assay assays assayNames
#'   colData rowData
#' @importFrom S4Vectors metadata DataFrame
#' @importFrom DESeq2 DESeqDataSetFromMatrix DESeq results lfcShrink rlog
#'   varianceStabilizingTransformation normTransform estimateSizeFactors counts
#' @importFrom edgeR DGEList calcNormFactors cpm thinCounts estimateDisp
#'   glmQLFit glmQLFTest
#' @importFrom matrixStats rowVars rowMedians
#' @importFrom ggplot2 ggplot aes geom_col geom_point geom_hline geom_vline
#'   scale_fill_manual scale_color_manual labs theme theme_bw theme_classic
#'   element_blank element_line element_rect element_text margin rel unit
#' @importFrom pheatmap pheatmap
#' @importFrom stats sd mad median prcomp ks.test quantile p.adjust wilcox.test
#'   as.formula model.matrix setNames na.omit
#' @importFrom utils read.delim combn
#' @importFrom grDevices colorRampPalette
"_PACKAGE"
