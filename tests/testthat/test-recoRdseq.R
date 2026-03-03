## tests/testthat/test-recoRdseq.R

library(testthat)
library(recoRdseq)
library(SummarizedExperiment)
library(S4Vectors)

# ── Shared fixture ─────────────────────────────────────────────────────────────
input_dir <- system.file("extdata", package = "recoRdseq")

make_synthetic_rec <- function() {
  set.seed(42)
  n_genes <- 120
  n_samples <- 8
  counts <- matrix(
    rnbinom(n_genes * n_samples, mu = 80, size = 2),
    nrow = n_genes,
    ncol = n_samples
  )
  counts[1:10, 5:8] <- counts[1:10, 5:8] + 40
  rownames(counts) <- paste0("gene", seq_len(n_genes))
  colnames(counts) <- paste0("s", seq_len(n_samples))
  meta <- S4Vectors::DataFrame(
    condition = rep(c("control group", "drug-A"), each = 4),
    batch = rep(c(1, 1, 2, 2), 2),
    row.names = colnames(counts)
  )
  SummarizedExperiment(
    assays = list(genomeCounts = counts),
    colData = meta
  )
}

# ── zscorestandardize ──────────────────────────────────────────────────────────
test_that("zscorestandardize returns zero-mean unit-variance output", {
  x <- c(1, 2, 3, 4, 5)
  z <- zscorestandardize(x)
  expect_equal(round(mean(z), 10), 0)
  expect_equal(round(sd(z), 10), 1)
})

test_that("zscorestandardize median method works", {
  x <- c(1, 2, 3, 4, 100)          # outlier present
  z_mean   <- zscorestandardize(x, method = "mean")
  z_median <- zscorestandardize(x, method = "median")
  # MAD is less influenced by the outlier, so median-based z-scores are larger.
  expect_gt(abs(z_median[5]), abs(z_mean[5]))
})

test_that("zscorestandardize handles constant vectors", {
  expect_equal(zscorestandardize(c(5, 5, 5)), c(0, 0, 0))
})

test_that("zscorestandardize rejects non-numeric input", {
  expect_error(zscorestandardize(c("a", "b")))
})

# ── recoRdseq.input ────────────────────────────────────────────────────────────
test_that("recoRdseq.input returns a SummarizedExperiment", {
  rec <- recoRdseq.input(input_dir)
  expect_s4_class(rec, "SummarizedExperiment")
})

test_that("recoRdseq.input creates genomeCounts assay", {
  rec <- recoRdseq.input(input_dir)
  expect_true("genomeCounts" %in% assayNames(rec))
})

test_that("recoRdseq.input colData matches count column names", {
  rec <- recoRdseq.input(input_dir)
  expect_identical(rownames(colData(rec)), colnames(assay(rec, "genomeCounts")))
})

test_that("recoRdseq.input stops on missing genomeCounts", {
  expect_error(recoRdseq.input(tempdir()))
})

# ── recoRdseq.preprocess ──────────────────────────────────────────────────────
test_that("recoRdseq.preprocess returns a SummarizedExperiment", {
  rec    <- recoRdseq.input(input_dir)
  rec_pp <- recoRdseq.preprocess(rec, min_sample_counts = 1000)
  expect_s4_class(rec_pp, "SummarizedExperiment")
})

test_that("recoRdseq.preprocess removes samples below min_sample_counts", {
  rec    <- recoRdseq.input(input_dir)
  # Use a very high threshold so at least some samples are dropped
  rec_pp <- recoRdseq.preprocess(rec, min_sample_counts = 1e9)
  expect_lt(ncol(rec_pp), ncol(rec))
})

test_that("recoRdseq.preprocess removes lowest-expressed features", {
  rec    <- recoRdseq.input(input_dir)
  rec_pp <- recoRdseq.preprocess(
    rec,
    min_sample_counts = 1000,
    remove_low_count_feature_percent = 10
  )
  expect_lt(nrow(rec_pp), nrow(rec))
})

test_that("recoRdseq.preprocess always removes genes with all-zero counts", {
  rec <- recoRdseq.input(input_dir)
  mat <- assay(rec, "genomeCounts")
  zero_gene <- rownames(mat)[1]
  mat[zero_gene, ] <- 0
  assay(rec, "genomeCounts") <- mat

  rec_pp <- recoRdseq.preprocess(
    rec,
    min_sample_counts = 0,
    remove_low_count_feature_percent = 0
  )

  expect_false(zero_gene %in% rownames(rec_pp))
})

test_that("recoRdseq.preprocess stops on non-SE input", {
  expect_error(recoRdseq.preprocess(list()), "SummarizedExperiment")
})

test_that("recoRdseq.preprocess detects low-depth outliers using automatic replicate groups", {
  rec <- recoRdseq.input(input_dir)
  mat <- assay(rec, "genomeCounts")
  sample_id <- names(which.max(colSums(mat)))
  mat[, sample_id] <- 0
  assay(rec, "genomeCounts") <- mat

  rec_pp <- recoRdseq.preprocess(
    rec,
    min_sample_counts = 0,
    outlier_z_threshold = 2,
    min_samples_per_group = 3
  )
  expect_true(sample_id %in% S4Vectors::metadata(rec_pp)$outliers)
})

test_that("recoRdseq.preprocess validates group_by columns", {
  rec <- recoRdseq.input(input_dir)
  expect_error(
    recoRdseq.preprocess(rec, min_sample_counts = 0, group_by = "missing_col"),
    "group_by columns not found"
  )
})

test_that("recoRdseq.preprocess applies configurable deficit gate for low outliers", {
  counts <- matrix(
    c(
      rep(85, 5),   # s1 (controlled low sample)
      rep(100, 5),  # s2
      rep(102, 5),  # s3
      rep(98, 5),   # s4
      rep(101, 5),  # s5
      rep(99, 5)    # s6
    ),
    nrow = 5,
    byrow = FALSE
  )
  rownames(counts) <- paste0("g", seq_len(nrow(counts)))
  colnames(counts) <- paste0("s", seq_len(ncol(counts)))
  rec <- SummarizedExperiment(
    assays = list(genomeCounts = counts),
    colData = S4Vectors::DataFrame(
      condition = rep("A", ncol(counts)),
      row.names = colnames(counts)
    )
  )

  rec_with_gate <- recoRdseq.preprocess(
    rec,
    min_sample_counts = 0,
    outlier_z_threshold = 0,
    group_by = "condition",
    outlier_min_deficit_fraction = 0.25
  )
  expect_false("s1" %in% S4Vectors::metadata(rec_with_gate)$outliers)

  rec_no_gate <- recoRdseq.preprocess(
    rec,
    min_sample_counts = 0,
    outlier_z_threshold = 0,
    group_by = "condition",
    outlier_min_deficit_fraction = 0
  )
  expect_true("s1" %in% S4Vectors::metadata(rec_no_gate)$outliers)
})

# ── recoRdseq.transform ───────────────────────────────────────────────────────
test_that("recoRdseq.transform totalCount adds normCounts assay", {
  rec    <- recoRdseq.input(input_dir)
  rec_pp <- recoRdseq.preprocess(rec, min_sample_counts = 1000)
  rec_tc <- recoRdseq.transform(rec_pp, method = "totalCount")
  expect_true("normCounts" %in% assayNames(rec_tc))
})

test_that("recoRdseq.transform log2 produces finite non-negative values", {
  rec    <- recoRdseq.input(input_dir)
  rec_pp <- recoRdseq.preprocess(rec, min_sample_counts = 1000)
  rec_l2 <- recoRdseq.transform(rec_pp, method = "log2")
  norm_mat <- assay(rec_l2, "normCounts")
  expect_true(all(is.finite(norm_mat)))
  expect_true(all(norm_mat >= 0))
})

test_that("recoRdseq.transform tmm adds normCounts assay", {
  rec    <- recoRdseq.input(input_dir)
  rec_pp <- recoRdseq.preprocess(rec, min_sample_counts = 1000)
  rec_t  <- recoRdseq.transform(rec_pp, method = "tmm")
  expect_true("normCounts" %in% assayNames(rec_t))
})

test_that("recoRdseq.transform defaults to rlog", {
  skip_if_not_installed("DESeq2")
  rec <- make_synthetic_rec()
  rec_default <- recoRdseq.transform(rec, normalize_by = "condition")
  rec_rlog <- recoRdseq.transform(rec, method = "rlog", normalize_by = "condition")
  expect_equal(
    as.matrix(assay(rec_default, "normCounts")),
    as.matrix(assay(rec_rlog, "normCounts")),
    tolerance = 1e-12
  )
})

test_that("recoRdseq.transform rejects unknown method", {
  rec    <- recoRdseq.input(input_dir)
  rec_pp <- recoRdseq.preprocess(rec, min_sample_counts = 1000)
  expect_error(recoRdseq.transform(rec_pp, method = "unknown"))
})

test_that("recoRdseq.transform validates normalize_by", {
  rec    <- recoRdseq.input(input_dir)
  rec_pp <- recoRdseq.preprocess(rec, min_sample_counts = 1000)
  expect_error(
    recoRdseq.transform(rec_pp, method = "totalCount", normalize_by = "missing_group"),
    "normalize_by column not found"
  )
})

test_that("distributionSimilarityMetrics returns zero for identical vectors", {
  metrics <- distributionSimilarityMetrics(c(1, 2, 3, 4), c(1, 2, 3, 4))

  expect_equal(unname(metrics[["ks_statistic"]]), 0)
  expect_equal(unname(metrics[["emd_l1"]]), 0)
})

test_that("distributionSimilarityMetrics handles NA values and all-zero vectors", {
  metrics_na <- distributionSimilarityMetrics(
    c(0, NA_real_, 2, 4),
    c(0, 1, 2, 4)
  )
  metrics_zero <- distributionSimilarityMetrics(rep(0, 4), rep(0, 4))

  expect_equal(unname(metrics_na[["ks_statistic"]]), 0)
  expect_equal(unname(metrics_na[["emd_l1"]]), 0)
  expect_equal(unname(metrics_zero[["ks_statistic"]]), 0)
  expect_equal(unname(metrics_zero[["emd_l1"]]), 0)
})

test_that("distributionSimilarityMetrics validates inputs and sparse finite data", {
  expect_error(
    distributionSimilarityMetrics("a", c(1, 2, 3)),
    "must both be numeric"
  )
  expect_error(
    distributionSimilarityMetrics(c(1, 2), c(1, 2, 3)),
    "same length"
  )

  metrics <- distributionSimilarityMetrics(
    c(NA_real_, Inf),
    c(NA_real_, 1)
  )
  expect_true(all(is.na(metrics)))
})

test_that("distributionSimilarityMetrics captures average shifts and triggers warnings", {
  metrics <- distributionSimilarityMetrics(1:100, (1:100) + 0.4)
  data <- cbind(1:100, 1:100, (1:100) + 0.4, (1:100) + 0.4)
  colnames(data) <- c("A1", "A2", "B1", "B2")
  sample_metadata <- data.frame(
    condition = c("A", "A", "B", "B"),
    row.names = colnames(data)
  )

  expect_lt(unname(metrics[["ks_statistic"]]), 0.25)
  expect_gt(unname(metrics[["emd_l1"]]), 0.3)
  expect_warning(
    recoRdseq:::.ks_warn_by_group(
      data,
      sample_metadata,
      ks_threshold = 0.25,
      emd_threshold = 0.3,
      method = "synthetic",
      group_col = "condition"
    ),
    regexp = "KS=.*threshold=0\\.250.*EMD=.*threshold=0\\.300"
  )
})

test_that("recoRdseq.transform warning path leaves normCounts intact", {
  counts <- matrix(
    c(
      rep(1, 10),
      rep(1, 10),
      rep(100, 10),
      rep(100, 10)
    ),
    nrow = 10,
    ncol = 4
  )
  rownames(counts) <- paste0("g", seq_len(nrow(counts)))
  colnames(counts) <- c("A1", "A2", "B1", "B2")
  rec <- SummarizedExperiment(
    assays = list(genomeCounts = counts),
    colData = S4Vectors::DataFrame(
      condition = c("A", "A", "B", "B"),
      row.names = colnames(counts)
    )
  )

  expect_warning(
    rec_norm <- recoRdseq.transform(
      rec,
      method = "log2",
      normalize_by = "condition"
    ),
    regexp = "KS=.*threshold=0\\.250.*EMD=.*threshold=0\\.300"
  )

  expect_true("normCounts" %in% assayNames(rec_norm))
  expect_equal(dim(assay(rec_norm, "normCounts")), dim(counts))
})

# ── recoRdseq.DE ───────────────────────────────────────────────────────────────
test_that("recoRdseq.DE supports explicit DESeq2 Wald tests with covariates", {
  skip_if_not_installed("DESeq2")
  rec <- make_synthetic_rec()
  rec_de <- recoRdseq.DE(
    rec,
    model_design = "~batch + condition",
    de_methods = "DESeq2",
    compare_by = "condition",
    deseq2_test = "Wald"
  )
  res <- S4Vectors::metadata(rec_de)$DESeq2_results
  expect_true(is.data.frame(res))
  expect_true("padj" %in% colnames(res))
  expect_true(any(grepl("^log2FoldChange", colnames(res))))
})

test_that("recoRdseq.DE supports explicit DESeq2 LRT", {
  skip_if_not_installed("DESeq2")
  rec <- make_synthetic_rec()
  rec_de <- recoRdseq.DE(
    rec,
    model_design = "~batch + condition",
    de_methods = "DESeq2",
    compare_by = "condition",
    deseq2_test = "LRT",
    lrt_reduced_model = "~batch"
  )
  res <- S4Vectors::metadata(rec_de)$DESeq2_results
  expect_true(is.data.frame(res))
  expect_true(all(c("pvalue", "padj") %in% colnames(res)))
})

test_that("recoRdseq.DE supports edgeR coefficient selection", {
  skip_if_not_installed("edgeR")
  rec <- make_synthetic_rec()
  coef_name <- grep(
    "^condition",
    colnames(stats::model.matrix(~ batch + condition, data = as.data.frame(colData(rec)))),
    value = TRUE
  )[1]
  rec_de <- recoRdseq.DE(
    rec,
    model_design = "~batch + condition",
    de_methods = "edgeR",
    edger_coefficient = coef_name
  )
  res <- S4Vectors::metadata(rec_de)$edgeR_results
  expect_true(is.data.frame(res))
  expect_true("padj" %in% colnames(res))
})

test_that("recoRdseq.DE result tables are sorted by padj", {
  skip_if_not_installed("DESeq2")
  skip_if_not_installed("edgeR")
  rec <- make_synthetic_rec()
  rec_de <- recoRdseq.DE(
    rec,
    model_design = "~condition",
    de_methods = c("DESeq2", "edgeR", "wilcoxon"),
    compare_by = "condition",
    wilcoxon_exclude_percentile = 0,
    wilcoxon_n_permutations = 100,
    wilcoxon_permutation_seed = 1
  )

  check_sorted_padj <- function(df) {
    expect_true("padj" %in% colnames(df))
    padj <- df$padj
    if (any(!is.na(padj))) {
      finite <- padj[!is.na(padj)]
      expect_true(all(diff(finite) >= -1e-12))
    }
    if (any(is.na(padj))) {
      first_na <- which(is.na(padj))[1]
      expect_true(all(is.na(padj[first_na:length(padj)])))
    }
  }

  check_sorted_padj(S4Vectors::metadata(rec_de)$DESeq2_results)
  check_sorted_padj(S4Vectors::metadata(rec_de)$edgeR_results)
  check_sorted_padj(S4Vectors::metadata(rec_de)$wilcoxon_results)
})

test_that("recoRdseq.DE wilcoxon excludes exclusive sparse zeros by non-sparse median rank", {
  counts <- matrix(
    c(
      10, 10, 10, 10,
      0, 0, 1, 1,
      0, 0, 9, 9,
      0, 0, 0, 0,
      0, 0, 2, 2,
      0, 0, 7, 7,
      5, 8, 6, 9
    ),
    nrow = 7,
    byrow = TRUE
  )
  rownames(counts) <- paste0("g", seq_len(nrow(counts)))
  colnames(counts) <- c("A1", "A2", "B1", "B2")
  rec <- SummarizedExperiment(
    assays = list(genomeCounts = counts),
    colData = S4Vectors::DataFrame(
      condition = c("A", "A", "B", "B"),
      row.names = colnames(counts)
    )
  )

  rec_de <- recoRdseq.DE(
    rec,
    de_methods = "wilcoxon",
    compare_by = "condition",
    wilcoxon_exclude_percentile = 50
  )
  res <- S4Vectors::metadata(rec_de)$wilcoxon_results
  excluded <- stats::setNames(res$excluded, res$geneID)
  reasons <- stats::setNames(res$exclude_reason, res$geneID)

  expect_true(excluded[["g2"]])
  expect_false(excluded[["g3"]])
  expect_true(excluded[["g5"]])
  expect_false(excluded[["g6"]])
  expect_true(excluded[["g4"]])
  expect_equal(reasons[["g4"]], "all_zero_both_groups")
  expect_match(reasons[["g2"]], "median_rank_p50$")
})

test_that("recoRdseq.DE wilcoxon normalization depends on post-exclusion gene set", {
  counts <- matrix(
    c(
      10, 10, 10, 10,
      0, 0, 1, 1,
      0, 0, 9, 9,
      0, 0, 0, 0,
      0, 0, 2, 2,
      0, 0, 7, 7,
      5, 8, 6, 9
    ),
    nrow = 7,
    byrow = TRUE
  )
  rownames(counts) <- paste0("g", seq_len(nrow(counts)))
  colnames(counts) <- c("A1", "A2", "B1", "B2")
  rec <- SummarizedExperiment(
    assays = list(genomeCounts = counts),
    colData = S4Vectors::DataFrame(
      condition = c("A", "A", "B", "B"),
      row.names = colnames(counts)
    )
  )

  rec_de_low <- recoRdseq.DE(
    rec,
    de_methods = "wilcoxon",
    compare_by = "condition",
    wilcoxon_exclude_percentile = 0
  )
  rec_de_high <- recoRdseq.DE(
    rec,
    de_methods = "wilcoxon",
    compare_by = "condition",
    wilcoxon_exclude_percentile = 100
  )

  res_low <- S4Vectors::metadata(rec_de_low)$wilcoxon_results
  res_high <- S4Vectors::metadata(rec_de_high)$wilcoxon_results
  lfc_low <- res_low$log2FoldChange[res_low$geneID == "g1"]
  lfc_high <- res_high$log2FoldChange[res_high$geneID == "g1"]

  expect_true(abs(lfc_low - lfc_high) > 1e-8)
})

test_that("recoRdseq.DE wilcoxon rescues top-rank exclusive sparse zeros unless sparse detection is too shallow", {
  counts_high_detection <- matrix(
    c(
      0, 0, 90, 88,
      6, 6, 100, 99,
      5, 5, 50, 52,
      4, 4, 40, 38,
      3, 3, 30, 32,
      2, 2, 20, 19,
      1, 0, 10, 9,
      0, 1, 5, 5,
      0, 0, 2, 2,
      0, 0, 1, 1
    ),
    nrow = 10,
    byrow = TRUE
  )
  counts_low_detection <- matrix(
    c(
      0, 0, 90, 88,
      6, 6, 100, 99,
      5, 5, 50, 52,
      0, 0, 40, 38,
      0, 0, 30, 32,
      0, 0, 20, 19,
      0, 0, 10, 9,
      0, 0, 5, 5,
      0, 0, 2, 2,
      0, 0, 1, 1
    ),
    nrow = 10,
    byrow = TRUE
  )

  rownames(counts_high_detection) <- paste0("g", seq_len(nrow(counts_high_detection)))
  colnames(counts_high_detection) <- c("A1", "A2", "B1", "B2")
  rownames(counts_low_detection) <- paste0("g", seq_len(nrow(counts_low_detection)))
  colnames(counts_low_detection) <- c("A1", "A2", "B1", "B2")

  make_rec <- function(counts) {
    SummarizedExperiment(
      assays = list(genomeCounts = counts),
      colData = S4Vectors::DataFrame(
        condition = c("A", "A", "B", "B"),
        row.names = colnames(counts)
      )
    )
  }

  rec_high <- recoRdseq.DE(
    make_rec(counts_high_detection),
    de_methods = "wilcoxon",
    compare_by = "condition",
    wilcoxon_exclude_percentile = 95
  )
  rec_low <- recoRdseq.DE(
    make_rec(counts_low_detection),
    de_methods = "wilcoxon",
    compare_by = "condition",
    wilcoxon_exclude_percentile = 95
  )

  res_high <- S4Vectors::metadata(rec_high)$wilcoxon_results
  res_low <- S4Vectors::metadata(rec_low)$wilcoxon_results
  excluded_high <- stats::setNames(res_high$excluded, res_high$geneID)
  excluded_low <- stats::setNames(res_low$excluded, res_low$geneID)
  reasons_low <- stats::setNames(res_low$exclude_reason, res_low$geneID)

  expect_false(excluded_high[["g1"]])
  expect_true(excluded_low[["g1"]])
  expect_match(reasons_low[["g1"]], "sparse_detection_le20_p95$")
})

test_that("recoRdseq.DE wilcoxon permutation calibration is reproducible", {
  counts <- matrix(
    c(
      10, 11, 12, 1, 1, 1,
      0, 0, 2, 5, 6, 7,
      4, 4, 5, 4, 4, 5,
      20, 21, 19, 10, 9, 11,
      1, 2, 1, 8, 7, 9,
      6, 7, 8, 6, 7, 8
    ),
    nrow = 6,
    byrow = TRUE
  )
  rownames(counts) <- paste0("g", seq_len(nrow(counts)))
  colnames(counts) <- c("A1", "A2", "A3", "B1", "B2", "B3")
  rec <- SummarizedExperiment(
    assays = list(genomeCounts = counts),
    colData = S4Vectors::DataFrame(
      condition = c("A", "A", "A", "B", "B", "B"),
      row.names = colnames(counts)
    )
  )

  rec_de_1 <- recoRdseq.DE(
    rec,
    de_methods = "wilcoxon",
    compare_by = "condition",
    wilcoxon_exclude_percentile = 0,
    wilcoxon_n_permutations = 100,
    wilcoxon_permutation_seed = 7
  )
  rec_de_2 <- recoRdseq.DE(
    rec,
    de_methods = "wilcoxon",
    compare_by = "condition",
    wilcoxon_exclude_percentile = 0,
    wilcoxon_n_permutations = 100,
    wilcoxon_permutation_seed = 7
  )

  res_1 <- S4Vectors::metadata(rec_de_1)$wilcoxon_results
  res_2 <- S4Vectors::metadata(rec_de_2)$wilcoxon_results
  tested <- !res_1$excluded
  expect_equal(res_1$p.value[tested], res_2$p.value[tested], tolerance = 1e-12)
  expect_true(all(is.finite(res_1$p.value[tested])))
  expect_true(attr(res_1, "wilcoxon_permutations_used") > 0)
})

test_that("recoRdseq.DE wilcoxon reports calibrated and raw p-values", {
  counts <- matrix(
    c(
      10, 11, 12, 1, 1, 1,
      0, 0, 2, 5, 6, 7,
      4, 4, 5, 4, 4, 5,
      20, 21, 19, 10, 9, 11,
      1, 2, 1, 8, 7, 9,
      6, 7, 8, 6, 7, 8
    ),
    nrow = 6,
    byrow = TRUE
  )
  rownames(counts) <- paste0("g", seq_len(nrow(counts)))
  colnames(counts) <- c("A1", "A2", "A3", "B1", "B2", "B3")
  rec <- SummarizedExperiment(
    assays = list(genomeCounts = counts),
    colData = S4Vectors::DataFrame(
      condition = c("A", "A", "A", "B", "B", "B"),
      row.names = colnames(counts)
    )
  )

  rec_de <- recoRdseq.DE(
    rec,
    de_methods = "wilcoxon",
    compare_by = "condition",
    wilcoxon_exclude_percentile = 0,
    wilcoxon_n_permutations = 100,
    wilcoxon_permutation_seed = 7
  )
  res <- S4Vectors::metadata(rec_de)$wilcoxon_results
  tested <- !res$excluded

  expect_true(any(is.finite(res$p.value[tested])))
  expect_true(any(is.finite(res$p.value.raw_wilcox[tested])))
  expect_true(attr(res, "wilcoxon_permutations_used") > 0)
  expect_true(attr(res, "wilcoxon_permutations_requested") == 100)
})

# ── recoRdseq.filterDEG ───────────────────────────────────────────────────────
test_that("recoRdseq.filterDEG filters by max_adjusted_p_value correctly", {
  fake_de <- data.frame(
    geneID = c("geneA", "geneB", "geneC"),
    padj   = c(0.01, 0.06, 0.001),
    stringsAsFactors = FALSE
  )
  sig <- recoRdseq.filterDEG(fake_de, max_adjusted_p_value = 0.05)
  expect_setequal(sig, c("geneA", "geneC"))
})

test_that("recoRdseq.filterDEG top_n overrides max_adjusted_p_value filter", {
  fake_de <- data.frame(
    geneID = c("geneA", "geneB", "geneC"),
    padj   = c(0.01, 0.06, 0.001),
    stringsAsFactors = FALSE
  )
  top2 <- recoRdseq.filterDEG(fake_de, top_n = 2)
  expect_length(top2, 2)
  # Best two by padj order: geneC (0.001), geneA (0.01)
  expect_equal(top2[1], "geneC")
})

test_that("recoRdseq.filterDEG supports absolute log-fold-change filtering", {
  fake_de <- data.frame(
    geneID = c("geneA", "geneB", "geneC"),
    padj = c(0.01, 0.01, 0.01),
    log2FoldChange = c(1.2, 0.8, -1.5),
    stringsAsFactors = FALSE
  )
  sig <- recoRdseq.filterDEG(
    fake_de,
    max_adjusted_p_value = 0.05,
    min_abs_log2_fold_change = 1
  )
  expect_setequal(sig, c("geneA", "geneC"))
})

test_that("recoRdseq.filterDEG uses logFC column for edgeR-style outputs", {
  rec <- make_synthetic_rec()
  S4Vectors::metadata(rec)$edgeR_results <- data.frame(
    geneID = c("geneA", "geneB", "geneC"),
    padj = c(0.01, 0.01, 0.01),
    logFC = c(1.1, 0.7, -1.3),
    stringsAsFactors = FALSE
  )
  sig <- recoRdseq.filterDEG(
    rec,
    de_methods = "edgeR",
    max_adjusted_p_value = 0.05,
    min_abs_log2_fold_change = 1
  )
  expect_setequal(sig, c("geneA", "geneC"))
})

test_that("recoRdseq.filterDEG stops on missing padj column", {
  bad_df <- data.frame(gene = "x", pvalue = 0.01)
  expect_error(recoRdseq.filterDEG(bad_df))
})

test_that("recoRdseq.filterDEG truncates top-n safely", {
  fake_de <- data.frame(
    geneID = c("geneA", "geneB"),
    padj = c(0.3, 0.1),
    stringsAsFactors = FALSE
  )
  top5 <- recoRdseq.filterDEG(fake_de, top_n = 5)
  expect_equal(top5, c("geneB", "geneA"))
  expect_false(any(is.na(top5)))
})

test_that("recoRdseq.filterDEG validates max_adjusted_p_value and top_n inputs", {
  fake_de <- data.frame(geneID = "geneA", padj = 0.1)
  expect_error(
    recoRdseq.filterDEG(fake_de, max_adjusted_p_value = -0.1),
    "between 0 and 1"
  )
  expect_error(recoRdseq.filterDEG(fake_de, top_n = 0), "positive integer")
  expect_error(
    recoRdseq.filterDEG(fake_de, min_abs_log2_fold_change = -1),
    "non-negative numeric value"
  )
})

test_that("recoRdseq.filterDEG accepts SummarizedExperiment input directly", {
  rec <- make_synthetic_rec()
  fake_res <- data.frame(
    geneID = c("geneA", "geneB", "geneC"),
    padj = c(0.01, 0.2, 0.04),
    stringsAsFactors = FALSE
  )
  S4Vectors::metadata(rec)$DESeq2_results <- fake_res
  sig <- recoRdseq.filterDEG(rec, de_method = "DESeq2", max_adjusted_p_value = 0.05)
  expect_setequal(sig, c("geneA", "geneC"))
})

test_that("recoRdseq.filterDEG defaults to intersection across available methods", {
  rec <- make_synthetic_rec()
  S4Vectors::metadata(rec)$DESeq2_results <- data.frame(
    geneID = c("geneA", "geneB", "geneC"),
    padj = c(0.01, 0.03, 0.2),
    stringsAsFactors = FALSE
  )
  S4Vectors::metadata(rec)$edgeR_results <- data.frame(
    geneID = c("geneA", "geneC", "geneD"),
    padj = c(0.02, 0.03, 0.6),
    stringsAsFactors = FALSE
  )
  S4Vectors::metadata(rec)$wilcoxon_results <- data.frame(
    geneID = c("geneA", "geneB", "geneD"),
    p.adj = c(0.04, 0.2, 0.04),
    stringsAsFactors = FALSE
  )

  sig <- recoRdseq.filterDEG(rec, max_adjusted_p_value = 0.05)
  expect_equal(sig, "geneA")
})

test_that("recoRdseq.filterDEG supports union across methods", {
  rec <- make_synthetic_rec()
  S4Vectors::metadata(rec)$DESeq2_results <- data.frame(
    geneID = c("geneA", "geneB", "geneC"),
    padj = c(0.01, 0.03, 0.2),
    stringsAsFactors = FALSE
  )
  S4Vectors::metadata(rec)$edgeR_results <- data.frame(
    geneID = c("geneA", "geneC", "geneD"),
    padj = c(0.02, 0.03, 0.6),
    stringsAsFactors = FALSE
  )
  S4Vectors::metadata(rec)$wilcoxon_results <- data.frame(
    geneID = c("geneA", "geneB", "geneD"),
    p.adj = c(0.04, 0.2, 0.04),
    stringsAsFactors = FALSE
  )

  sig <- recoRdseq.filterDEG(
    rec,
    combine_methods = "union",
    max_adjusted_p_value = 0.05
  )
  expect_setequal(sig, c("geneA", "geneB", "geneC", "geneD"))
})

test_that("recoRdseq.filterDEG errors when requested DE method is missing", {
  rec <- make_synthetic_rec()
  S4Vectors::metadata(rec)$edgeR_results <- data.frame(
    geneID = c("geneA", "geneB"),
    padj = c(0.01, 0.2),
    stringsAsFactors = FALSE
  )
  expect_error(
    recoRdseq.filterDEG(rec, de_methods = "DESeq2"),
    "No DE results found for method\\(s\\): DESeq2"
  )
})

# ── save helpers ───────────────────────────────────────────────────────────────
test_that("recoRdseq.saveDEG writes csv/txt without row numbers or quotes", {
  deg <- c("geneA", "geneB")
  csv_file <- tempfile(fileext = ".csv")
  txt_file <- tempfile(fileext = ".txt")

  recoRdseq.saveDEG(deg, csv_file, file_format = "csv")
  recoRdseq.saveDEG(deg, txt_file, file_format = "txt")

  csv_lines <- readLines(csv_file, warn = FALSE)
  txt_lines <- readLines(txt_file, warn = FALSE)

  expect_equal(csv_lines[1], "geneID")
  expect_true("geneA" %in% csv_lines)
  expect_true("geneB" %in% csv_lines)
  expect_false(any(grepl('\"', csv_lines, fixed = TRUE)))

  expect_equal(txt_lines, deg)
  expect_false(any(grepl('\"', txt_lines, fixed = TRUE)))
})

test_that("recoRdseq.saveDEG exports full DESeq2 table with default DEG flag", {
  rec <- make_synthetic_rec()
  S4Vectors::metadata(rec)$DESeq2_results <- data.frame(
    geneID = c("geneA", "geneB", "geneC"),
    log2FoldChange = c(1.2, -0.8, 0.4),
    padj = c(0.01, 0.2, 0.03),
    stringsAsFactors = FALSE
  )

  out_file <- tempfile(fileext = ".csv")
  recoRdseq.saveDEG(rec, out_file, file_format = "csv")

  saved <- utils::read.csv(out_file, check.names = FALSE, stringsAsFactors = FALSE)
  expect_true(all(c("geneID", "isDEG") %in% colnames(saved)))
  expect_equal(saved$isDEG[saved$geneID == "geneA"], TRUE)
  expect_equal(saved$isDEG[saved$geneID == "geneB"], FALSE)
  expect_equal(saved$isDEG[saved$geneID == "geneC"], TRUE)
})

test_that("recoRdseq.saveDEG marks a provided custom DEG list on the full DE table", {
  rec <- make_synthetic_rec()
  S4Vectors::metadata(rec)$DESeq2_results <- data.frame(
    geneID = c("geneA", "geneB", "geneC"),
    log2FoldChange = c(1.2, -0.8, 0.4),
    padj = c(0.01, 0.2, 0.03),
    stringsAsFactors = FALSE
  )
  custom_deg <- c("geneB")

  out_file <- tempfile(fileext = ".txt")
  recoRdseq.saveDEG(
    custom_deg,
    out_file,
    file_format = "txt",
    recordseq_data = rec,
    deg_flag_column = "is_custom_deg"
  )

  saved <- utils::read.delim(out_file, check.names = FALSE, stringsAsFactors = FALSE)
  expect_true(all(c("geneID", "is_custom_deg") %in% colnames(saved)))
  expect_equal(saved$is_custom_deg[saved$geneID == "geneA"], FALSE)
  expect_equal(saved$is_custom_deg[saved$geneID == "geneB"], TRUE)
  expect_equal(saved$is_custom_deg[saved$geneID == "geneC"], FALSE)
})

test_that("recoRdseq.saveDEG falls back to first available method when DESeq2 is missing", {
  rec <- make_synthetic_rec()
  S4Vectors::metadata(rec)$edgeR_results <- data.frame(
    geneID = c("geneA", "geneB", "geneC"),
    logFC = c(1.2, -0.8, 0.4),
    padj = c(0.01, 0.2, 0.03),
    stringsAsFactors = FALSE
  )

  out_file <- tempfile(fileext = ".csv")
  expect_warning(
    recoRdseq.saveDEG(rec, out_file, file_format = "csv"),
    "No DESeq2 results found; using edgeR results"
  )

  saved <- utils::read.csv(out_file, check.names = FALSE, stringsAsFactors = FALSE)
  expect_true(all(c("geneID", "isDEG") %in% colnames(saved)))
  expect_equal(saved$isDEG[saved$geneID == "geneA"], TRUE)
  expect_equal(saved$isDEG[saved$geneID == "geneB"], FALSE)
  expect_equal(saved$isDEG[saved$geneID == "geneC"], TRUE)
})

test_that("recoRdseq.savePlots writes ggplot objects to pdf", {
  p <- ggplot2::ggplot(
    data.frame(x = 1:3, y = c(2, 1, 3)),
    ggplot2::aes(x = x, y = y)
  ) + ggplot2::geom_point()

  out_dir <- tempfile(pattern = "recordseq_plots_")
  saved <- recoRdseq.savePlots(
    plot_objects = list(scatter = p),
    output_dir = out_dir,
    filename_prefix = "testplot"
  )

  expect_true(length(saved) == 1)
  expect_true(file.exists(saved[1]))
  expect_match(basename(saved[1]), "^testplot_scatter\\.pdf$")
})

# ── recoRdseq.plot (fast, bar + pca only) ────────────────────────────────────
test_that("recoRdseq.plot returns a list with requested plot types", {
  rec    <- recoRdseq.input(input_dir)
  rec_pp <- recoRdseq.preprocess(rec, min_sample_counts = 1000)
  group_col <- colnames(as.data.frame(colData(rec_pp)))[1]
  plots  <- recoRdseq.plot(rec_pp, plot_types = c("bar", "pca"), color_by = group_col)
  expect_type(plots, "list")
  expect_named(plots, c("bar", "pca"))
})

test_that("recoRdseq.plot bar shows group means with sample-level dots", {
  rec    <- recoRdseq.input(input_dir)
  rec_pp <- recoRdseq.preprocess(rec, min_sample_counts = 1000)
  group_col <- colnames(as.data.frame(colData(rec_pp)))[1]
  plots  <- recoRdseq.plot(rec_pp, plot_types = "bar", color_by = group_col)
  expect_s3_class(plots$bar, "gg")
  expect_equal(plots$bar$labels$x, group_col)
  expect_equal(plots$bar$labels$y, "genomeCounts")

  layer_stats <- vapply(plots$bar$layers, function(layer) class(layer$stat)[1], character(1))
  layer_geoms <- vapply(plots$bar$layers, function(layer) class(layer$geom)[1], character(1))
  expect_true("StatSummary" %in% layer_stats)
  expect_true("GeomErrorbar" %in% layer_geoms)
  expect_true("GeomPoint" %in% layer_geoms)
  expect_s3_class(plots$bar$theme$axis.ticks, "element_line")
})

test_that("recoRdseq.plot feature_bar supports multiple features and assay choice", {
  rec <- recoRdseq.input(input_dir)
  rec_pp <- recoRdseq.preprocess(rec, min_sample_counts = 1000)
  group_col <- colnames(as.data.frame(colData(rec_pp)))[1]
  assay(rec_pp, "normCounts") <- log2(assay(rec_pp, "genomeCounts") + 1)
  feature_ids <- rownames(assay(rec_pp, "genomeCounts"))[1:3]

  plots_default <- recoRdseq.plot(
    rec_pp,
    plot_types = "feature_bar",
    color_by = group_col,
    feature_ids = feature_ids
  )
  expect_s3_class(plots_default$feature_bar, "gg")
  expect_equal(plots_default$feature_bar$labels$y, "normCounts")
  expect_true(inherits(plots_default$feature_bar$facet, "FacetWrap"))
  geom_classes <- vapply(
    plots_default$feature_bar$layers,
    function(layer) class(layer$geom)[1],
    character(1)
  )
  expect_true("GeomBoxplot" %in% geom_classes)
  expect_true("GeomPoint" %in% geom_classes)
  expect_setequal(unique(as.character(plots_default$feature_bar$data$feature)), feature_ids)

  plots_raw <- recoRdseq.plot(
    rec_pp,
    plot_types = "feature_bar",
    color_by = group_col,
    feature_ids = feature_ids[1],
    feature_data_assay = "genomeCounts"
  )
  expect_s3_class(plots_raw$feature_bar, "gg")
  expect_equal(plots_raw$feature_bar$labels$y, "genomeCounts")
})

test_that("split plot functions return expected object classes", {
  rec <- recoRdseq.input(input_dir)
  rec_pp <- recoRdseq.preprocess(rec, min_sample_counts = 1000)
  group_col <- colnames(as.data.frame(colData(rec_pp)))[1]
  assay(rec_pp, "normCounts") <- log2(assay(rec_pp, "genomeCounts") + 1)
  feature_ids <- rownames(assay(rec_pp, "genomeCounts"))[1:2]

  p_stats <- recoRdseq.plotStats(rec_pp, color_by = group_col)
  expect_s3_class(p_stats, "gg")

  p_features <- recoRdseq.plotFeatures(
    rec_pp,
    feature_ids = feature_ids,
    color_by = group_col
  )
  expect_s3_class(p_features, "gg")
  feature_geom_classes <- vapply(p_features$layers, function(layer) class(layer$geom)[1], character(1))
  expect_true("GeomBoxplot" %in% feature_geom_classes)

  p_pca <- recoRdseq.plotPCA(rec_pp, color_by = group_col)
  expect_s3_class(p_pca, "gg")

  p_umap <- recoRdseq.plotUMAP(rec_pp, color_by = group_col)
  expect_s3_class(p_umap, "gg")

  skip_if_not_installed("pheatmap")
  p_heatmap <- recoRdseq.plotHeatmap(rec_pp, color_by = group_col, top_variable_features = 20)
  expect_true(inherits(p_heatmap, "pheatmap"))
})

test_that("recoRdseq.plot supports faceting by multiple color_by and bar_value columns", {
  rec <- recoRdseq.input(input_dir)
  rec_pp <- recoRdseq.preprocess(rec, min_sample_counts = 1000)
  group_col <- colnames(as.data.frame(colData(rec_pp)))[1]
  plots <- recoRdseq.plot(
    rec_pp,
    plot_types = "bar",
    color_by = c(group_col, "identifiedSpacers"),
    bar_value = c("genomeCounts", "uniqueSpacers")
  )
  expect_s3_class(plots$bar, "gg")
  expect_true(inherits(plots$bar$facet, "FacetGrid") || inherits(plots$bar$facet, "FacetWrap"))
})

test_that("recoRdseq.plot heatmap supports DEG and custom feature sources", {
  skip_if_not_installed("pheatmap")
  rec <- make_synthetic_rec()
  custom_features <- rownames(assay(rec, "genomeCounts"))[1:12]
  S4Vectors::metadata(rec)$DESeq2_results <- data.frame(
    geneID = custom_features,
    padj = seq(0.001, 0.012, length.out = length(custom_features)),
    stringsAsFactors = FALSE
  )

  p_custom <- recoRdseq.plot(
    rec,
    plot_types = "heatmap",
    color_by = "condition",
    heatmap_feature_source = "custom",
    heatmap_custom_features = custom_features
  )
  expect_true(inherits(p_custom$heatmap, "pheatmap"))
  expect_true(length(p_custom$heatmap$tree_row$order) >= 1)

  p_custom_limited <- recoRdseq.plot(
    rec,
    plot_types = "heatmap",
    color_by = "condition",
    heatmap_feature_source = "custom",
    heatmap_custom_features = custom_features,
    heatmap_n_features = 5
  )
  expect_true(inherits(p_custom_limited$heatmap, "pheatmap"))
  expect_equal(length(p_custom_limited$heatmap$tree_row$order), 5)

  p_deg <- recoRdseq.plot(
    rec,
    plot_types = "heatmap",
    color_by = "condition",
    heatmap_feature_source = "deg",
    heatmap_de_methods = "DESeq2",
    heatmap_max_adjusted_p_value = 0.05
  )
  expect_true(inherits(p_deg$heatmap, "pheatmap"))
})

test_that("recoRdseq.plot volcano shows all available comparisons", {
  rec <- make_synthetic_rec()
  n_genes <- nrow(assay(rec, "genomeCounts"))
  S4Vectors::metadata(rec)$DESeq2_results <- data.frame(
    geneID = rownames(assay(rec, "genomeCounts")),
    log2FoldChange = stats::rnorm(n_genes),
    padj = stats::runif(n_genes),
    log2FoldChange.drug_vs_control = stats::rnorm(n_genes),
    padj.drug_vs_control = stats::runif(n_genes),
    stringsAsFactors = FALSE
  )

  plots <- recoRdseq.plot(
    rec,
    plot_types = "volcano",
    color_by = "condition",
    volcano_de_method = "DESeq2"
  )
  expect_s3_class(plots$volcano, "gg")
  expect_true("comparison" %in% colnames(plots$volcano$data))
  expect_setequal(
    unique(as.character(plots$volcano$data$comparison)),
    c("drug_vs_control")
  )
})

test_that("recoRdseq.plot umap uses Seurat-style axis arrows", {
  skip_if_not_installed("umap")
  rec <- recoRdseq.input(input_dir)
  rec_pp <- recoRdseq.preprocess(rec, min_sample_counts = 1000)
  group_col <- colnames(as.data.frame(colData(rec_pp)))[1]
  plots <- recoRdseq.plot(rec_pp, plot_types = "umap", color_by = group_col)

  expect_s3_class(plots$umap, "gg")
  geom_classes <- vapply(plots$umap$layers, function(layer) class(layer$geom)[1], character(1))
  expect_gte(sum(geom_classes == "GeomSegment"), 2)
  expect_gte(sum(geom_classes == "GeomText"), 2)
  expect_null(plots$umap$labels$x)
  expect_null(plots$umap$labels$y)
})

test_that("recoRdseq.plot stops on non-SE input", {
  expect_error(recoRdseq.plot(list()), "SummarizedExperiment")
})
