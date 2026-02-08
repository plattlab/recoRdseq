#' Return z-score standardized values
#'
#' This function takes in a numeric vector or matrix. It calculates and returns
#' the z-score standardized value of each element.
#'
#' @param x input vector or matrix
#' @param method the method for standardization, either 'mean' or 'median'. Default is 'mean'.
#' @return z-score standardized input
#' @export
zscorestandardize <- function(x, method = "mean") {
  if (!is.numeric(x)) {
    stop("non numeric values!")
  }
  if (length(x) == 0) {
    return(x)
  }

  if (method == "mean") {
    s <- stats::sd(x)
    if (is.na(s) || s == 0) {
      return(rep(0, length(x)))
    }
    (x - mean(x)) / s
  } else if (method == "median") {
    mad_value <- stats::mad(x, constant = 1.4826)
    if (is.na(mad_value) || mad_value == 0) {
      return(rep(0, length(x)))
    }
    (x - stats::median(x)) / mad_value
  } else {
    stop("Invalid method. Choose either \"mean\" or \"median\".")
  }
}

#' Find replicates
#'
#' This function takes in a metadata matrix and returns a vector of unique
#' integer identifiers for each unique metadata row.
#'
#' @param metaData A data frame containing metadata for the samples in the data matrix.
#' @return A vector of unique integer identifiers for each unique metadata row.
.findreplicates <- function(metaData) {
  metaData_collapsed <- if (ncol(metaData) > 1) {
    apply(metaData, 1, paste0, collapse = "")
  } else {
    as.vector(metaData[, 1])
  }

  unique_meta <- unique(metaData_collapsed)
  mapmetaData <- data.frame(d = unique_meta, n = seq_along(unique_meta))
  replicates <- mapmetaData$n[match(metaData_collapsed, mapmetaData$d)]

  return(replicates)
}

.read_sample_table <- function(path) {
  tab <- utils::read.delim(path,
                           header = TRUE,
                           check.names = FALSE,
                           stringsAsFactors = FALSE)
  if (nrow(tab) == 0) {
    stop("No rows found in ", path)
  }
  tab <- .normalize_sample_table(tab)
  if (anyDuplicated(rownames(tab))) {
    stop("Duplicate sample identifiers in ", path)
  }
  tab
}

.normalize_sample_table <- function(tab) {
  tab <- as.data.frame(tab, stringsAsFactors = FALSE)
  if (nrow(tab) == 0) {
    return(tab)
  }
  if ("sampleName" %in% colnames(tab)) {
    rownames(tab) <- tab$sampleName
    tab <- tab[, setdiff(colnames(tab), "sampleName"), drop = FALSE]
  } else {
    default_rownames <- all(rownames(tab) == as.character(seq_len(nrow(tab))))
    first_col_unique <- ncol(tab) > 1 && length(unique(tab[[1]])) == nrow(tab)
    if (default_rownames && first_col_unique) {
      rownames(tab) <- tab[[1]]
      tab <- tab[, -1, drop = FALSE]
    } else if (ncol(tab) > 1 &&
               (is.character(tab[[1]]) || is.factor(tab[[1]]))) {
      rownames(tab) <- tab[[1]]
      tab <- tab[, -1, drop = FALSE]
    }
  }
  tab
}

.coerce_numeric_matrix <- function(mat, context = "matrix") {
  mat <- as.matrix(mat)
  if (!is.numeric(mat)) {
    na_before <- sum(is.na(mat))
    suppressWarnings(storage.mode(mat) <- "numeric")
    if (sum(is.na(mat)) > na_before) {
      warning("NAs introduced while coercing ", context, " to numeric")
    }
  }
  mat
}

.read_counts_matrix <- function(path) {
  raw <- utils::read.delim(path,
                           header = TRUE,
                           check.names = FALSE,
                           stringsAsFactors = FALSE)
  if (ncol(raw) < 1) {
    stop("Counts matrix has no columns: ", path)
  }

  if (is.character(raw[[1]]) || is.factor(raw[[1]])) {
    rownames(raw) <- raw[[1]]
    raw <- raw[, -1, drop = FALSE]
  }
  if (anyDuplicated(rownames(raw))) {
    stop("Duplicate feature identifiers in ", path)
  }

  annotation_cols <- intersect(colnames(raw), c("Chr", "Start", "End", "Strand", "Length"))
  if (length(annotation_cols) > 0) {
    row_data <- raw[, annotation_cols, drop = FALSE]
    counts <- raw[, setdiff(colnames(raw), annotation_cols), drop = FALSE]
  } else {
    counts <- raw
    row_data <- data.frame(row.names = rownames(raw))
  }

  counts <- .coerce_numeric_matrix(counts, context = path)
  list(counts = counts, row_data = row_data)
}

.get_plasmid_counts <- function(rec) {
  if (!is.null(rec) && inherits(rec, "SummarizedExperiment")) {
    if ("plasmidCounts" %in% SummarizedExperiment::assayNames(rec)) {
      return(SummarizedExperiment::assay(rec, "plasmidCounts"))
    }
    if (!is.null(S4Vectors::metadata(rec)$plasmidCounts)) {
      return(S4Vectors::metadata(rec)$plasmidCounts)
    }
  }
  NULL
}

.ks_warn_by_group <- function(data, metaData, threshold = 0.25, method = NULL) {
  if (is.null(metaData) || nrow(metaData) == 0) {
    return(invisible(NULL))
  }

  if (!is.data.frame(metaData)) {
    metaData <- as.data.frame(metaData)
  }
  if (ncol(metaData) == 0) {
    return(invisible(NULL))
  }

  group_col <- colnames(metaData)[1]
  groups <- metaData[[group_col]]
  groups <- as.factor(groups)
  if (length(levels(groups)) < 2) {
    return(invisible(NULL))
  }

  combos <- utils::combn(levels(groups), 2, simplify = FALSE)
  data <- as.matrix(data)

  warnings <- character(0)
  for (pair in combos) {
    idx1 <- which(groups == pair[1])
    idx2 <- which(groups == pair[2])
    if (length(idx1) == 0 || length(idx2) == 0) {
      next
    }
    vec1 <- as.numeric(data[, idx1, drop = FALSE])
    vec2 <- as.numeric(data[, idx2, drop = FALSE])
    vec1 <- vec1[is.finite(vec1)]
    vec2 <- vec2[is.finite(vec2)]
    if (length(vec1) < 2 || length(vec2) < 2) {
      next
    }

    ks <- suppressWarnings(stats::ks.test(vec1, vec2))
    D <- unname(ks$statistic)
    if (!is.na(D) && D > threshold) {
      warnings <- c(
        warnings,
        paste0(pair[1], " vs ", pair[2], ": ", sprintf("%.3f", D))
      )
    }
  }

  if (length(warnings) > 0) {
    prefix <- if (is.null(method)) {
      "KS statistic > 0.25 between groups after normalization: "
    } else {
      paste0("KS statistic > 0.25 between groups after normalization (", method, "): ")
    }
    warning(prefix, paste(warnings, collapse = "; "))
  }

  invisible(NULL)
}

.removeOutliers <- function(rec, max_z_score = 3, method = "median") {
  data <- SummarizedExperiment::assay(rec, "genomeCounts")
  metaData <- SummarizedExperiment::colData(rec)

  if (!is.data.frame(metaData)) {
    metaData <- as.data.frame(metaData)
  }
  if (!identical(rownames(metaData), colnames(data))) {
    common <- intersect(rownames(metaData), colnames(data))
    if (length(common) == 0) {
      stop("No overlapping sample names between data and metadata")
    }
    data <- data[, common, drop = FALSE]
    metaData <- metaData[common, , drop = FALSE]
    rec <- rec[, common, drop = FALSE]
  }
  if (nrow(metaData) == 0) {
    return(rec)
  }

  if (!identical(colnames(data), rownames(metaData))) {
    common <- intersect(colnames(data), rownames(metaData))
    if (length(common) == 0) {
      stop("No overlapping sample names between counts and metadata")
    }
    rec <- rec[, common, drop = FALSE]
    data <- SummarizedExperiment::assay(rec, "genomeCounts")
    metaData <- as.data.frame(SummarizedExperiment::colData(rec))
  }

  replicates <- .findreplicates(metaData)
  order_idx <- order(replicates)
  data <- data[, order_idx, drop = FALSE]
  metaData <- metaData[order_idx, , drop = FALSE]
  replicates <- replicates[order_idx]

  rep_rm <- data.frame(replicates = replicates, libsize = colSums(data))
  rownames(rep_rm) <- rownames(metaData)

  Z <- numeric(nrow(rep_rm))
  for (rep in unique(replicates)) {
    idx <- which(rep_rm$replicates == rep)
    Z[idx] <- zscorestandardize(rep_rm$libsize[idx], method)
  }
  Z[!is.finite(Z)] <- 0

  k <- integer(0)
  for (i in seq_along(Z)) {
    if (abs(Z[i]) > max_z_score) {
      replicate_group <- rep_rm$replicates[i]
      group_data <- rep_rm$libsize[rep_rm$replicates == replicate_group]
      if ((mean(group_data) - rep_rm$libsize[i]) > 0.25 * mean(group_data)) {
        k <- c(k, i)
      }
    }
  }

  if (length(k) > 0) {
    outlier_samples <- rownames(rep_rm)[k]
    rec <- rec[, !colnames(rec) %in% outlier_samples, drop = FALSE]
    S4Vectors::metadata(rec)$outliers <- outlier_samples
  }

  return(rec)
}

#' Create SummarizedExperiment Object
#'
#' This function reads genome counts, metadata, and optionally summary statistics
#' and plasmid counts. It creates a SummarizedExperiment object with genomeCounts
#' as an assay. Plasmid counts are stored in metadata and added as an assay only
#' when their feature rows match genomeCounts.
#'
#' @param genomeCounts A string specifying the path to the genome counts file.
#' @param metaData A string specifying the path to the metadata file.
#' @param summaryStats An optional string specifying the path to the summary statistics file.
#' @param plasmidCounts An optional string specifying the path to the plasmid counts file.
#' @return A SummarizedExperiment object containing genome counts as assays and metadata as colData.
#' @export
recoRdseq.input <- function(genomeCounts,
                            metaData = NULL,
                            summaryStats = NULL,
                            plasmidCounts = NULL) {
  # Convenience: if 'genomeCounts' is a directory, attempt to discover standard filenames.
  if (dir.exists(genomeCounts)) {
    input_dir <- genomeCounts
    candidates <- list(
      genomeCounts = c("genomeCounts.txt", "genomeCounts.tsv", "genome_counts.txt", "genome_counts.tsv"),
      metaData = c("metaData.txt", "metadata.txt", "meta_data.txt"),
      summaryStats = c("summaryStats.txt", "summary_stats.txt"),
      plasmidCounts = c("plasmidCounts.txt", "plasmidCounts.tsv", "plasmid_counts.txt", "plasmid_counts.tsv")
    )

    pick_file <- function(files) {
      for (f in files) {
        p <- file.path(input_dir, f)
        if (file.exists(p)) {
          return(p)
        }
      }
      NULL
    }

    genomeCounts <- pick_file(candidates$genomeCounts)
    if (is.null(genomeCounts)) {
      stop("Could not find genome counts in directory: ", input_dir)
    }
    if (is.null(metaData)) {
      metaData <- pick_file(candidates$metaData)
    }
    if (is.null(metaData)) {
      stop("Could not find metaData in directory (or metaData not provided): ", input_dir)
    }
    if (is.null(summaryStats)) {
      summaryStats <- pick_file(candidates$summaryStats)
    }
    if (is.null(plasmidCounts)) {
      plasmidCounts <- pick_file(candidates$plasmidCounts)
    }
  }

  if (missing(genomeCounts) || is.null(genomeCounts)) {
    stop("genomeCounts must be a file path, or a directory containing genomeCounts.txt")
  }
  if (is.null(metaData)) {
    stop("metaData must be provided (file path) or present in the input directory")
  }

  genome <- .read_counts_matrix(genomeCounts)
  meta <- if (is.character(metaData) && length(metaData) == 1) {
    .read_sample_table(metaData)
  } else {
    .normalize_sample_table(metaData)
  }

  summary <- NULL
  if (!is.null(summaryStats)) {
    summary <- if (is.character(summaryStats) && length(summaryStats) == 1) {
      .read_sample_table(summaryStats)
    } else {
      .normalize_sample_table(summaryStats)
    }
  }

  plasmid <- NULL
  if (!is.null(plasmidCounts)) {
    plasmid <- if (is.character(plasmidCounts) && length(plasmidCounts) == 1) {
      .read_counts_matrix(plasmidCounts)
    } else {
      list(counts = .coerce_numeric_matrix(plasmidCounts, context = "plasmidCounts"),
           row_data = data.frame(row.names = rownames(plasmidCounts)))
    }
  }

  sample_names <- colnames(genome$counts)
  sample_names <- intersect(sample_names, rownames(meta))
  if (!is.null(summary)) {
    sample_names <- intersect(sample_names, rownames(summary))
  }
  if (!is.null(plasmid)) {
    sample_names <- intersect(sample_names, colnames(plasmid$counts))
  }

  if (length(sample_names) == 0) {
    stop("No overlapping sample names across inputs")
  }

  dropped_genome <- setdiff(colnames(genome$counts), sample_names)
  if (length(dropped_genome) > 0) {
    warning("Dropping genome count samples not in metadata: ", paste(dropped_genome, collapse = ", "))
  }
  dropped_meta <- setdiff(rownames(meta), sample_names)
  if (length(dropped_meta) > 0) {
    warning("Dropping metadata samples not in counts: ", paste(dropped_meta, collapse = ", "))
  }
  if (!is.null(summary)) {
    dropped_summary <- setdiff(rownames(summary), sample_names)
    if (length(dropped_summary) > 0) {
      warning("Dropping summaryStats samples not in counts/metadata: ",
              paste(dropped_summary, collapse = ", "))
    }
  }
  if (!is.null(plasmid)) {
    dropped_plasmid <- setdiff(colnames(plasmid$counts), sample_names)
    if (length(dropped_plasmid) > 0) {
      warning("Dropping plasmid count samples not in counts/metadata: ",
              paste(dropped_plasmid, collapse = ", "))
    }
  }

  genome$counts <- genome$counts[, sample_names, drop = FALSE]
  meta <- meta[sample_names, , drop = FALSE]
  if (!is.null(summary)) {
    summary <- summary[sample_names, , drop = FALSE]
  }
  if (!is.null(plasmid)) {
    plasmid$counts <- plasmid$counts[, sample_names, drop = FALSE]
  }

  col_data <- meta
  if (!is.null(summary)) {
    extra_cols <- setdiff(colnames(summary), colnames(col_data))
    if (length(extra_cols) > 0) {
      col_data <- cbind(col_data, summary[, extra_cols, drop = FALSE])
    }
  }

  rec <- SummarizedExperiment::SummarizedExperiment(
    assays = list(genomeCounts = genome$counts),
    rowData = S4Vectors::DataFrame(genome$row_data),
    colData = S4Vectors::DataFrame(col_data)
  )

  if (!is.null(plasmid)) {
    S4Vectors::metadata(rec)$plasmidCounts <- plasmid$counts
    S4Vectors::metadata(rec)$plasmidRowData <- plasmid$row_data
    if (identical(rownames(plasmid$counts), rownames(genome$counts))) {
      SummarizedExperiment::assays(rec)[["plasmidCounts"]] <- plasmid$counts
    }
  }

  return(rec)
}

#' Preprocess data for Record-seq analysis
#'
#' This function filters lowly expressed genes, removes samples with low counts,
#' and performs outlier detection.
#'
#' @param rec A SummarizedExperiment object containing genome counts as assays and metadata as colData.
#' @param minCountsPerSample minimum cumulative counts per sample
#' @param removeLowestGenePercent percentage of genes to remove based on lowest expression
#' @param max_z_score maximum z-score threshold for outlier detection
#' @return A SummarizedExperiment object with filtered assays and metadata.
#' @export
recoRdseq.preprocess <- function(rec,
                                minCountsPerSample = 5000,
                                removeLowestGenePercent = NULL,
                                max_z_score = 3) {
  if (!inherits(rec, "SummarizedExperiment")) {
    stop("rec must be a SummarizedExperiment")
  }

  data <- SummarizedExperiment::assay(rec, "genomeCounts")

  if (is.null(removeLowestGenePercent)) {
    keep_genes <- rowSums(data) > 0
  } else {
    if (!is.numeric(removeLowestGenePercent) ||
        removeLowestGenePercent < 0 ||
        removeLowestGenePercent > 100) {
      stop("removeLowestGenePercent must be between 0 and 100")
    }
    rowSumsData <- rowSums(data)
    quantileValue <- stats::quantile(rowSumsData, probs = removeLowestGenePercent / 100)
    keep_genes <- rowSumsData > quantileValue
  }

  rec <- rec[keep_genes, , drop = FALSE]

  sampleIdx <- which(colSums(SummarizedExperiment::assay(rec, "genomeCounts")) < minCountsPerSample)
  for (assay_name in SummarizedExperiment::assayNames(rec)) {
    assay_data <- SummarizedExperiment::assay(rec, assay_name)
    sampleIdx <- union(sampleIdx, which(colSums(assay_data) < minCountsPerSample))
  }

  if (length(sampleIdx) > 0) {
    rec <- rec[, -sampleIdx, drop = FALSE]
  }

  rec <- .removeOutliers(rec, max_z_score = max_z_score)

  return(rec)
}

.total_count_norm <- function(data) {
  lib_sizes <- colSums(data)
  if (any(lib_sizes == 0)) {
    warning("Zero library sizes found; adding a pseudocount for total-count normalization")
    lib_sizes <- lib_sizes + 1
  }
  scale_factor <- stats::median(lib_sizes)
  norm <- sweep(data, 2, lib_sizes, "/") * scale_factor
  log2(norm + 1)
}

.tmm_norm <- function(data) {
  y <- edgeR::DGEList(data)
  y <- edgeR::calcNormFactors(y, method = "TMM")
  tmm <- edgeR::cpm(y, log = FALSE)
  log2(tmm + 1)
}

.rtcas_norm <- function(data, plasmid_counts, feature = c("rtcas1", "cas2")) {
  feature <- match.arg(feature)
  if (is.null(plasmid_counts)) {
    stop("Plasmid counts not available for RT-Cas1/Cas2 normalization")
  }
  if (!identical(colnames(data), colnames(plasmid_counts))) {
    common <- intersect(colnames(data), colnames(plasmid_counts))
    if (length(common) == 0) {
      stop("No overlapping sample names between genome and plasmid counts")
    }
    data <- data[, common, drop = FALSE]
    plasmid_counts <- plasmid_counts[, common, drop = FALSE]
  }

  if (feature == "rtcas1") {
    idx <- grep("rt[-_ ]?cas1", rownames(plasmid_counts), ignore.case = TRUE)
  } else {
    idx <- grep("\\bcas2\\b", rownames(plasmid_counts), ignore.case = TRUE)
  }
  if (length(idx) == 0) {
    stop("Requested plasmid feature not found for normalization: ", feature)
  }
  if (length(idx) > 1) {
    warning("Multiple plasmid features matched; using the first match")
    idx <- idx[1]
  }

  feature_counts <- as.numeric(plasmid_counts[idx, ])
  if (any(feature_counts <= 0, na.rm = TRUE)) {
    warning("Zero or negative plasmid feature counts found; adding a pseudocount")
    feature_counts <- feature_counts + 1
  }
  scale_factor <- stats::median(feature_counts, na.rm = TRUE)
  norm <- sweep(data, 2, feature_counts, "/") * scale_factor
  log2(norm + 1)
}

#' Normalize and transform Record-seq counts data
#'
#' This function normalizes and/or transforms counts using the specified method.
#' It also issues a warning if the KS statistic between any pair of experimental
#' groups (defined by the first metadata column) exceeds 0.25.
#'
#' @param data input counts matrix as data frame; rows = genes, cols = samples
#'   or a SummarizedExperiment object containing genomeCounts.
#' @param metaData input metaData matrix as data frame; rows = samples, cols = metaData factors
#' @param transformation "log2", "rlog", "vst", "sizeFactorNorm", "tmm",
#'   "thinCounts", "totalCount", "rtcas1", or "cas2".
#' @return transformed counts matrix or updated SummarizedExperiment if data is a SummarizedExperiment
#' @export
recoRdseq.transform <- function(data, metaData, transformation = "vst") {
  rec <- NULL
  if (inherits(data, "SummarizedExperiment")) {
    rec <- data
    data <- SummarizedExperiment::assay(rec, "genomeCounts")
    if (missing(metaData) || is.null(metaData)) {
      metaData <- as.data.frame(SummarizedExperiment::colData(rec))
    }
  }

  data <- .coerce_numeric_matrix(data, context = "counts")

  if (!missing(metaData) && !is.null(metaData)) {
    if (!is.data.frame(metaData)) {
      metaData <- as.data.frame(metaData)
    }
    if (!identical(rownames(metaData), colnames(data))) {
      common <- intersect(rownames(metaData), colnames(data))
      if (length(common) == 0) {
        stop("No overlapping sample names between data and metadata")
      }
      data <- data[, common, drop = FALSE]
      metaData <- metaData[common, , drop = FALSE]
      if (!is.null(rec)) {
        rec <- rec[, common, drop = FALSE]
      }
    }
  }

  method <- tolower(transformation)
  if (method == "log2") {
    data_transformed <- log2(data + 1)
  } else if (method == "rlog") {
    if (missing(metaData) || is.null(metaData)) {
      stop("metaData is required for rlog transformation")
    }
    data_transformed <- .deseq(data, metaData, output = "rlog")
  } else if (method == "vst") {
    if (missing(metaData) || is.null(metaData)) {
      stop("metaData is required for vst transformation")
    }
    data_transformed <- .deseq(data, metaData, output = "vst")
  } else if (method == "tmm") {
    data_transformed <- .tmm_norm(data)
  } else if (method == "thincounts") {
    minLibSize <- min(colSums(data, na.rm = FALSE, dims = 1), na.rm = FALSE)
    data_transformed <- edgeR::thinCounts(data, prob = NULL, target.size = minLibSize)
    data_transformed <- log2(data_transformed + 1)
  } else if (method == "sizefactornorm") {
    if (missing(metaData) || is.null(metaData)) {
      stop("metaData is required for sizeFactorNorm transformation")
    }
    data_transformed <- .deseq(data, metaData, output = "sizeFactorNorm")
  } else if (method == "totalcount") {
    data_transformed <- .total_count_norm(data)
  } else if (method %in% c("rtcas1", "cas2")) {
    if (is.null(rec)) {
      stop("RT-Cas1/Cas2 normalization requires a SummarizedExperiment input")
    }
    plasmid_counts <- .get_plasmid_counts(rec)
    data_transformed <- .rtcas_norm(data, plasmid_counts, feature = method)
  } else {
    stop("Unknown transformation: ", transformation)
  }

  if (!missing(metaData) && !is.null(metaData)) {
    .ks_warn_by_group(data_transformed, metaData, threshold = 0.25, method = transformation)
  }

  if (!is.null(rec)) {
    SummarizedExperiment::assays(rec)[["normCounts"]] <- data_transformed
    S4Vectors::metadata(rec)$normalization_method <- transformation
    return(rec)
  }

  data_transformed
}

.deseq <- function(data,
                   metaData,
                   designFormula,
                   output = "result",
                   independentFiltering = TRUE,
                   lfcshrinkage = TRUE) {
  data <- apply(data, c(1, 2), round)
  colData <- data.frame(row.names = rownames(metaData))
  for (i in 1:dim(metaData)[2]) {
    colData[, i] <- as.factor(metaData[, i])
  }
  colnames(colData) <- colnames(metaData)
  if (missing(designFormula)) {
    if (length(colnames(colData)) == 1) {
      designFormula <- paste0("~", colnames(colData))
    } else {
      designFormula <- paste0("~", colnames(colData)[1])
    }
  }
  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = data,
    colData = colData,
    design = stats::as.formula(designFormula)
  )
  if (dim(metaData)[2] == 1 && length(unique(metaData[, 1])) == 2) {
    dds <- DESeq2::DESeq(dds)
  } else {
    dds <- DESeq2::DESeq(
      dds,
      test = "LRT",
      reduced =  ~ 1,
      useT = TRUE,
      minmu = 1e-6,
      minReplicatesForReplace = Inf
    )
  }
  if (output == "result") {
    if (length(unique(metaData[, 1])) == 2) {
      res <- DESeq2::results(dds, independentFiltering = independentFiltering)
      if (lfcshrinkage && requireNamespace("apeglm", quietly = TRUE)) {
        res <- DESeq2::lfcShrink(
          dds,
          coef = paste(
            colnames(colData)[1],
            levels(colData[, 1])[2],
            "vs",
            levels(colData[, 1])[1],
            sep = "_"
          ),
          type = "apeglm"
        )
      }
    } else {
      for (c in 2:length(unique(metaData[, 1]))) {
        res_temp <- DESeq2::results(
          dds,
          contrast = c(
            colnames(colData)[1],
            levels(colData[, 1])[c],
            levels(colData[, 1])[1]
          ),
          independentFiltering = independentFiltering
        )
        if (lfcshrinkage && requireNamespace("apeglm", quietly = TRUE)) {
          res_temp <- DESeq2::lfcShrink(
            dds,
            coef = paste(
              colnames(colData)[1],
              levels(colData[, 1])[c],
              "vs",
              levels(colData[, 1])[1],
              sep = "_"
            ),
            type = "apeglm"
          )
        }
        if (c == 2) {
          res <- res_temp
          colnames(res)[2] <- paste0(
            "log2FoldChange.",
            levels(colData[, 1])[c],
            "_vs_",
            levels(colData[, 1])[1]
          )
        } else {
          res$V1 <- res_temp$log2FoldChange
          colnames(res)[ncol(res)] <- paste0(
            "log2FoldChange.",
            levels(colData[, 1])[c],
            "_vs_",
            levels(colData[, 1])[1]
          )
        }
      }
    }
    res <- res[order(res$padj), ]
    b <- match(rownames(res), rownames(data))
    out <- data.frame(geneID = rownames(res), order = b, res)
    out
  } else if (output == "rlog") {
    rld <- DESeq2::rlog(dds, blind = FALSE)
    data_tf <- as.data.frame(SummarizedExperiment::assay(rld))
    data_tf
  } else if (output == "vst") {
    vsd <- DESeq2::varianceStabilizingTransformation(dds, blind = FALSE)
    data_tf <- as.data.frame(SummarizedExperiment::assay(vsd))
    data_tf
  } else if (output == "sizeFactorNorm") {
    data_tf <- as.data.frame(SummarizedExperiment::assay(DESeq2::normTransform(dds)))
    data_tf
  }
}

.edger <- function(data, metaData, designFormula, output = "result") {
  colData <- data.frame(row.names = rownames(metaData))
  for (i in 1:dim(metaData)[2]) {
    colData[, i] <- as.factor(metaData[, i])
  }
  colnames(colData) <- colnames(metaData)
  if (missing(designFormula)) {
    if (length(colnames(colData)) == 1) {
      designFormulaMatrix <-
        stats::model.matrix(stats::as.formula(paste0("~", colnames(colData))), colData)
    } else {
      designFormulaMatrix <-
        stats::model.matrix(stats::as.formula(paste0("~", colnames(colData)[1])), colData)
    }
  } else {
    designFormulaMatrix <- stats::model.matrix(stats::as.formula(designFormula), colData)
  }
  y <- edgeR::DGEList(data)
  y <- edgeR::calcNormFactors(y, method = "TMMwzp")
  if (output == "result") {
    if (dim(metaData)[2] == 1 &&
        length(unique(metaData[, 1])) == 2) {
      y <- edgeR::estimateDisp(y, designFormulaMatrix)
      fit <- edgeR::glmQLFit(y, designFormulaMatrix)
      qlf <- edgeR::glmQLFTest(fit, coef = 2)
      qlf <- qlf$table
    } else {
      y <- edgeR::estimateDisp(y, designFormulaMatrix)
      fit <- edgeR::glmQLFit(y, designFormulaMatrix)
      qlf <- edgeR::glmQLFTest(fit, coef = 2:length(colnames(designFormulaMatrix)))
      qlf <- qlf$table
    }
    padj <- stats::p.adjust(qlf$PValue, method = "BH")
    qlf <- data.frame(qlf, padj)
    oe <- order(qlf[, "padj"])
    res <- qlf[oe, ]
    baseMean <- rowMeans(t(t(data) / y$samples$norm.factors))
    b <- match(rownames(res), rownames(data))
    out <- data.frame(
      geneID = rownames(res),
      order = b,
      baseMean = baseMean[b],
      res
    )
    out
  } else if (output == "tmm") {
    tmm <- as.data.frame(edgeR::cpm(y))
    tmm
  }
}

.wilcoxon_test <- function(data,
                           metadata,
                           group,
                           exclude_percentile = 50,
                           pseudocount = 0.5) {
  if (!is.data.frame(metadata) || !group %in% colnames(metadata)) {
    stop("Metadata must be a data frame with a valid group column.")
  }
  if (!is.numeric(exclude_percentile) ||
      length(exclude_percentile) != 1 ||
      exclude_percentile < 0 ||
      exclude_percentile > 100) {
    stop("exclude_percentile must be a single number between 0 and 100.")
  }

  data <- .coerce_numeric_matrix(data, context = "genomeCounts")
  if (!identical(rownames(metadata), colnames(data))) {
    common <- intersect(rownames(metadata), colnames(data))
    if (length(common) == 0) {
      stop("No overlapping sample names between counts and metadata.")
    }
    data <- data[, common, drop = FALSE]
    metadata <- metadata[common, , drop = FALSE]
  }

  group_info <- metadata[[group]]
  keep_samples <- !is.na(group_info)
  if (!all(keep_samples)) {
    warning("Dropping samples with NA group labels for Wilcoxon test.")
    data <- data[, keep_samples, drop = FALSE]
    metadata <- metadata[keep_samples, , drop = FALSE]
    group_info <- group_info[keep_samples]
  }

  group_info <- factor(as.character(group_info), levels = unique(as.character(group_info)))
  group_levels <- levels(group_info)
  if (length(group_levels) != 2) {
    stop("Wilcoxon test requires exactly two groups in the specified group column.")
  }

  group1_indices <- which(group_info == group_levels[1])
  group2_indices <- which(group_info == group_levels[2])

  # Size-factor normalization (DESeq2), robust to zeros via 'poscounts'
  norm_counts <- NULL
  tryCatch(
    {
      counts_int <- round(data)
      storage.mode(counts_int) <- "integer"
      dds <- DESeq2::DESeqDataSetFromMatrix(
        countData = counts_int,
        colData = data.frame(row.names = colnames(counts_int)),
        design = ~ 1
      )
      dds <- DESeq2::estimateSizeFactors(dds, type = "poscounts")
      norm_counts <- DESeq2::counts(dds, normalized = TRUE)
    },
    error = function(e) {
      warning(
        "Failed DESeq2 size-factor normalization for Wilcoxon test; falling back to total-count scaling. ",
        "Reason: ", conditionMessage(e)
      )
    }
  )
  if (is.null(norm_counts)) {
    lib_sizes <- colSums(data)
    lib_sizes[lib_sizes == 0] <- 1
    scale_factor <- stats::median(lib_sizes)
    norm_counts <- sweep(data, 2, lib_sizes, "/") * scale_factor
  }

  median_group1 <- matrixStats::rowMedians(as.matrix(norm_counts[, group1_indices, drop = FALSE]))
  median_group2 <- matrixStats::rowMedians(as.matrix(norm_counts[, group2_indices, drop = FALSE]))
  log2_fold_change <- log2(median_group2 + pseudocount) - log2(median_group1 + pseudocount)

  # Exclusion criterion (as described): find the globally sparser group and
  # exclude genes with all-zero counts in that group and low median in the other.
  zero_frac1 <- mean(norm_counts[, group1_indices, drop = FALSE] == 0)
  zero_frac2 <- mean(norm_counts[, group2_indices, drop = FALSE] == 0)
  sparse_group <- if (zero_frac1 > zero_frac2) {
    group_levels[1]
  } else if (zero_frac2 > zero_frac1) {
    group_levels[2]
  } else {
    NA_character_
  }

  all_zero_g1 <- rowSums(norm_counts[, group1_indices, drop = FALSE] == 0) == length(group1_indices)
  all_zero_g2 <- rowSums(norm_counts[, group2_indices, drop = FALSE] == 0) == length(group2_indices)
  all_zero_both <- all_zero_g1 & all_zero_g2

  exclude <- all_zero_both
  exclude_reason <- rep(NA_character_, nrow(norm_counts))
  exclude_reason[all_zero_both] <- "all_zero_both_groups"

  if (!is.na(sparse_group)) {
    if (sparse_group == group_levels[1]) {
      all_zero_sparse <- all_zero_g1
      all_zero_other <- all_zero_g2
      other_medians <- median_group2
    } else {
      all_zero_sparse <- all_zero_g2
      all_zero_other <- all_zero_g1
      other_medians <- median_group1
    }

    exclusive_zero_sparse <- all_zero_sparse & !all_zero_other
    other_threshold <- stats::quantile(
      other_medians,
      probs = exclude_percentile / 100,
      na.rm = TRUE,
      names = FALSE
    )
    exclude_sparse_low <- exclusive_zero_sparse & (other_medians <= other_threshold)
    exclude <- exclude | exclude_sparse_low
    exclude_reason[exclude_sparse_low & is.na(exclude_reason)] <-
      paste0("exclusive_zero_in_sparse_group_low_other_median_p", exclude_percentile)
  }

  p_values <- rep(NA_real_, nrow(norm_counts))
  tested <- which(!exclude)
  for (i in tested) {
    x <- norm_counts[i, group1_indices]
    y <- norm_counts[i, group2_indices]
    p_values[i] <- suppressWarnings(
      stats::wilcox.test(x, y, exact = FALSE)$p.value
    )
  }

  padj <- rep(NA_real_, length(p_values))
  if (length(tested) > 0) {
    padj[tested] <- stats::p.adjust(p_values[tested], method = "BH")
  }

  results_df <- data.frame(
    geneID = rownames(norm_counts),
    log2FoldChange = log2_fold_change,
    p.value = p_values,
    padj = padj,
    excluded = exclude,
    exclude_reason = exclude_reason,
    stringsAsFactors = FALSE
  )
  attr(results_df, "sparse_group") <- sparse_group
  attr(results_df, "sparse_group_zero_fraction") <- c(
    stats::setNames(zero_frac1, group_levels[1]),
    stats::setNames(zero_frac2, group_levels[2])
  )
  attr(results_df, "exclude_percentile") <- exclude_percentile

  return(results_df)
}

#' Find differentially expressed genes using Record-seq data
#'
#' This function takes in a SummarizedExperiment object and performs
#' differential abundance analysis using the specified tool(s).
#'
#' @param rec A SummarizedExperiment object containing genome counts as assays and metadata as colData
#' @param designFormula any permitted combination of metaData factors in the metaData matrix, starting with "~"
#' @param tool package for Differential expression. can be 'DESeq2', 'edgeR', 'wilcoxon', or 'all'
#' @param independentFiltering logical indicating whether to use independent filtering in DESeq2
#' @return SummarizedExperiment with DE results stored in rowData
#' @export
recoRdseq.DE <- function(rec,
                         designFormula,
                         tool = c("DESeq2", "edgeR", "wilcoxon"),
                         independentFiltering = TRUE,
                         wilcoxon_exclude_percentile = 50) {
  data <- SummarizedExperiment::assay(rec, "genomeCounts")
  metaData <- SummarizedExperiment::colData(rec)

  if (!is.data.frame(metaData)) {
    metaData <- as.data.frame(metaData)
  }

  if (length(tool) == 1 && tolower(tool) == "all") {
    tool <- c("DESeq2", "edgeR", "wilcoxon")
  }

  for (method in tool) {
    if (!(method %in% c("DESeq2", "edgeR", "wilcoxon"))) {
      stop("Invalid DE tool choice!")
    }
    if (method == "DESeq2") {
      out.deseq2 <- .deseq(
        data,
        metaData,
        designFormula,
        output = "result",
        independentFiltering = independentFiltering
      )
      rec <- .store_de_results(rec, "DESeq2", out.deseq2)
    } else if (method == "edgeR") {
      out.edger <- .edger(data, metaData, designFormula, output = "result")
      rec <- .store_de_results(rec, "edgeR", out.edger)
    } else if (method == "wilcoxon") {
      group <- colnames(metaData)[1]
      n_groups <- length(unique(stats::na.omit(metaData[, group])))
      if (n_groups != 2) {
        msg <- paste0(
          "Wilcoxon test requires exactly two groups in the grouping column (",
          group,
          "); found ",
          n_groups,
          "."
        )
        if (length(tool) == 1) {
          stop(msg)
        } else {
          warning(msg, " Skipping wilcoxon.")
          next
        }
      }
      out.wilcox <- .wilcoxon_test(
        data,
        metaData,
        group,
        exclude_percentile = wilcoxon_exclude_percentile
      )
      rec <- .store_de_results(rec, "wilcoxon", out.wilcox)
    }
  }

  return(rec)
}

#' Filter top DE genes based on output of recoRdseq.DE function
#'
#' This function takes in the data frame generated by recoRdseq.DE and filters
#' genes based on adjusted p-value.
#'
#' @param genesDE data frame of genes with DE values generated by recoRdseq.DE
#' @param p maximum adjusted p-value
#' @param n maximum number of output genes (overrides p)
#' @return vector of DE genes
#' @export
recoRdseq.filterDEG <- function(genesDE, p = 0.05, n = NULL) {
  padj_col <- if ("padj" %in% colnames(genesDE)) {
    "padj"
  } else if ("p.adj" %in% colnames(genesDE)) {
    "p.adj"
  } else {
    stop("No adjusted p-value column found (padj or p.adj)")
  }

  gene_col <- if ("geneID" %in% colnames(genesDE)) {
    "geneID"
  } else if ("gene" %in% colnames(genesDE)) {
    "gene"
  } else {
    NULL
  }

  if (is.null(n)) {
    ord <- which(genesDE[[padj_col]] < p)
    if (!is.null(gene_col)) {
      as.character(genesDE[[gene_col]][ord])
    } else {
      rownames(genesDE)[ord]
    }
  } else {
    ord <- order(genesDE[[padj_col]])
    if (!is.null(gene_col)) {
      as.character(genesDE[[gene_col]][ord[1:n]])
    } else {
      rownames(genesDE)[ord[1:n]]
    }
  }
}

.get_de_results <- function(rec, method) {
  method <- match.arg(method, c("DESeq2", "edgeR", "wilcoxon"))
  slot_name <- paste0(method, "_results")
  res <- SummarizedExperiment::rowData(rec)[[slot_name]]
  if (is.null(res)) {
    res <- S4Vectors::metadata(rec)[[slot_name]]
  }
  res
}

.store_de_results <- function(rec, method, results) {
  slot_name <- paste0(method, "_results")
  stored <- TRUE
  tryCatch(
    {
      SummarizedExperiment::rowData(rec)[[slot_name]] <- results
    },
    error = function(e) {
      stored <<- FALSE
    }
  )
  S4Vectors::metadata(rec)[[slot_name]] <- results
  if (!stored) {
    warning("Failed to store ", slot_name, " in rowData; stored in metadata instead.")
  }
  rec
}

# Palette + themes for publication-ready plots ---------------------------------

.recordseq_palette <- function(n) {
  base <- c(
    "#1B9E77", # deep teal
    "#D95F02", # burnt orange
    "#7570B3", # muted violet
    "#E7298A", # magenta
    "#66A61E", # olive green
    "#E6AB02", # mustard
    "#A6761D", # brown
    "#666666"  # graphite
  )
  if (n <= length(base)) {
    return(base[seq_len(n)])
  }
  grDevices::colorRampPalette(base)(n)
}

.recordseq_theme_scatter <- function(base_size = 11, base_family = "Helvetica") {
  ggplot2::theme_classic(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(fill = NA, color = "#2B2D42", linewidth = 0.35),
      axis.line = ggplot2::element_blank(),
      legend.position = "right",
      legend.title = ggplot2::element_blank(),
      legend.key = ggplot2::element_blank(),
      legend.background = ggplot2::element_blank(),
      plot.background = ggplot2::element_rect(fill = "#FBFBF7", color = NA),
      panel.background = ggplot2::element_rect(fill = "#FBFBF7", color = NA),
      text = ggplot2::element_text(color = "#1A1A1A"),
      axis.text = ggplot2::element_text(color = "#1A1A1A")
    )
}

.recordseq_theme_bar <- function(base_size = 11, base_family = "Helvetica") {
  ggplot2::theme_minimal(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_line(color = "#D6D6CF", linewidth = 0.3),
      legend.position = "top",
      legend.title = ggplot2::element_blank(),
      legend.key = ggplot2::element_blank(),
      plot.background = ggplot2::element_rect(fill = "#FBFBF7", color = NA),
      panel.background = ggplot2::element_rect(fill = "#FBFBF7", color = NA),
      text = ggplot2::element_text(color = "#1A1A1A"),
      axis.text = ggplot2::element_text(color = "#1A1A1A")
    )
}

.recordseq_heatmap_palette <- function(n = 101) {
  grDevices::colorRampPalette(c("#1F2A44", "#FBFBF7", "#A63D40"))(n)
}

#' Plot Record-seq results
#'
#' This function generates plots for visualizing multiple aspects of the data,
#' including bar plots, PCA plots, UMAP plots, heatmaps, and volcano plots.
#'
#' @param rec A SummarizedExperiment object containing assays and metadata
#' @param plots Character vector indicating which plots to generate
#' @param assay_name Assay to use for plotting (default: "normCounts" if present, else "genomeCounts")
#' @param group Metadata column to use for grouping (default: first column)
#' @param bar_metric Column name in colData to use for the bar plot (e.g., "identifiedSpacers").
#'   If NULL, a sensible default is chosen when available.
#' @param de_method Differential analysis method to use for volcano plot
#' @param top_features Number of most variable features to use in PCA/UMAP/heatmap
#' @return A named list of plot objects
#' @export
recoRdseq.plot <- function(rec,
                           plots = c("bar", "pca", "umap", "heatmap", "volcano"),
                           assay_name = NULL,
                           group = NULL,
                           bar_metric = NULL,
                           de_method = "DESeq2",
                           top_features = 500) {
  if (!inherits(rec, "SummarizedExperiment")) {
    stop("rec must be a SummarizedExperiment")
  }

  if (is.null(assay_name)) {
    assay_name <- if ("normCounts" %in% SummarizedExperiment::assayNames(rec)) {
      "normCounts"
    } else {
      "genomeCounts"
    }
  }

  data <- SummarizedExperiment::assay(rec, assay_name)
  data <- .coerce_numeric_matrix(data, context = assay_name)
  metaData <- as.data.frame(SummarizedExperiment::colData(rec))

  if (!is.null(group) && !(group %in% colnames(metaData))) {
    stop("group column not found in metadata")
  }
  group_col <- if (!is.null(group)) {
    group
  } else if (ncol(metaData) > 0) {
    colnames(metaData)[1]
  } else {
    NULL
  }
  group_values <- if (!is.null(group_col) && group_col %in% colnames(metaData)) {
    metaData[[group_col]]
  } else {
    rep("group", ncol(data))
  }
  group_values <- factor(as.character(group_values), levels = unique(as.character(group_values)))
  group_colors <- .recordseq_palette(length(levels(group_values)))
  names(group_colors) <- levels(group_values)

  if (!identical(rownames(metaData), colnames(data))) {
    common <- intersect(rownames(metaData), colnames(data))
    if (length(common) == 0) {
      stop("No overlapping sample names between data and metadata")
    }
    data <- data[, common, drop = FALSE]
    metaData <- metaData[common, , drop = FALSE]
    if (!is.null(group_col) && !is.na(group_col) && group_col %in% colnames(metaData)) {
      group_values <- factor(as.character(metaData[[group_col]]), levels = levels(group_values))
    } else {
      group_values <- factor(rep("group", ncol(data)))
    }
    group_colors <- .recordseq_palette(length(levels(group_values)))
    names(group_colors) <- levels(group_values)
  }

  plots <- tolower(plots)
  out <- list()

  if ("bar" %in% plots) {
    metric <- bar_metric
    if (is.null(metric)) {
      if ("identifiedSpacers" %in% colnames(metaData)) {
        metric <- "identifiedSpacers"
      } else if ("uniqueSpacers" %in% colnames(metaData)) {
        metric <- "uniqueSpacers"
      } else if ("genomeCounts" %in% colnames(metaData)) {
        metric <- "genomeCounts"
      } else {
        metric <- NULL
      }
    }

    if (!is.null(metric) && metric %in% colnames(metaData)) {
      y <- metaData[[metric]]
      ylab <- metric
    } else {
      raw_counts <- SummarizedExperiment::assay(rec, "genomeCounts")
      raw_counts <- raw_counts[, colnames(data), drop = FALSE]
      y <- colSums(raw_counts)
      ylab <- "Library size (genomeCounts)"
      metric <- "library_size"
    }

    df <- data.frame(
      sample = colnames(data),
      value = as.numeric(y),
      group = group_values,
      stringsAsFactors = FALSE
    )
    out$bar <- ggplot2::ggplot(df, ggplot2::aes(x = sample, y = value, fill = group)) +
      ggplot2::geom_col(width = 0.85, color = "#2B2D42", linewidth = 0.15) +
      ggplot2::scale_fill_manual(values = group_colors, drop = FALSE) +
      ggplot2::labs(x = NULL, y = ylab) +
      .recordseq_theme_bar() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1))
  }

  if ("pca" %in% plots) {
    pca_input <- data
    if (!is.null(top_features) && nrow(pca_input) > top_features) {
      vars <- matrixStats::rowVars(pca_input)
      top_idx <- order(vars, decreasing = TRUE)[seq_len(top_features)]
      pca_input <- pca_input[top_idx, , drop = FALSE]
    }
    pca <- stats::prcomp(t(pca_input), center = TRUE, scale. = TRUE)
    var_expl <- (pca$sdev ^ 2) / sum(pca$sdev ^ 2)
    df <- data.frame(
      PC1 = pca$x[, 1],
      PC2 = pca$x[, 2],
      group = group_values,
      sample = colnames(data),
      stringsAsFactors = FALSE
    )
    out$pca <- ggplot2::ggplot(df, ggplot2::aes(x = PC1, y = PC2)) +
      ggplot2::geom_point(
        ggplot2::aes(fill = group),
        shape = 21,
        size = 3,
        stroke = 0.35,
        color = "#2B2D42",
        alpha = 0.95
      ) +
      ggplot2::scale_fill_manual(values = group_colors, drop = FALSE) +
      ggplot2::labs(
        x = paste0("PC1 (", round(var_expl[1] * 100, 1), "%)"),
        y = paste0("PC2 (", round(var_expl[2] * 100, 1), "%)")
      ) +
      .recordseq_theme_scatter()
  }

  if ("umap" %in% plots) {
    if (!requireNamespace("umap", quietly = TRUE)) {
      warning("UMAP plot requested but umap package is not installed")
    } else {
      umap_input <- data
      if (!is.null(top_features) && nrow(umap_input) > top_features) {
        vars <- matrixStats::rowVars(umap_input)
        top_idx <- order(vars, decreasing = TRUE)[seq_len(top_features)]
        umap_input <- umap_input[top_idx, , drop = FALSE]
      }
      set.seed(1)
      umap_res <- umap::umap(t(umap_input))
      df <- data.frame(
        UMAP1 = umap_res$layout[, 1],
        UMAP2 = umap_res$layout[, 2],
        group = group_values,
        sample = colnames(data),
        stringsAsFactors = FALSE
      )
      out$umap <- ggplot2::ggplot(df, ggplot2::aes(x = UMAP1, y = UMAP2)) +
        ggplot2::geom_point(
          ggplot2::aes(fill = group),
          shape = 21,
          size = 3,
          stroke = 0.35,
          color = "#2B2D42",
          alpha = 0.95
        ) +
        ggplot2::scale_fill_manual(values = group_colors, drop = FALSE) +
        ggplot2::labs(x = "UMAP1", y = "UMAP2") +
        .recordseq_theme_scatter()
    }
  }

  if ("heatmap" %in% plots) {
    heat_input <- data
    if (!is.null(top_features) && nrow(heat_input) > top_features) {
      vars <- matrixStats::rowVars(heat_input)
      top_idx <- order(vars, decreasing = TRUE)[seq_len(top_features)]
      heat_input <- heat_input[top_idx, , drop = FALSE]
    }
    annotation <- NULL
    if (!is.null(group_col) && group_col %in% colnames(metaData)) {
      annotation <- data.frame(group = group_values)
      rownames(annotation) <- colnames(data)
    }
    annotation_colors <- NULL
    if (!is.null(annotation)) {
      annotation_colors <- list(group = group_colors)
    }
    out$heatmap <- pheatmap::pheatmap(
      heat_input,
      scale = "row",
      annotation_col = annotation,
      annotation_colors = annotation_colors,
      color = .recordseq_heatmap_palette(101),
      show_colnames = FALSE
    )
  }

  if ("volcano" %in% plots) {
    res <- .get_de_results(rec, de_method)
    if (is.null(res)) {
      warning("No DE results found for method: ", de_method)
    } else {
      res_df <- as.data.frame(res)
      lfc_candidates <- grep("^log2FoldChange", colnames(res_df), value = TRUE)
      if (length(lfc_candidates) == 0) {
        stop("No log2FoldChange column found in DE results")
      }
      lfc_col <- lfc_candidates[1]
      padj_col <- if ("padj" %in% colnames(res_df)) {
        "padj"
      } else if ("p.adj" %in% colnames(res_df)) {
        "p.adj"
      } else if ("p.value" %in% colnames(res_df)) {
        "p.value"
      } else {
        stop("No p-value column found in DE results")
      }

      padj <- res_df[[padj_col]]
      padj[padj == 0] <- .Machine$double.xmin
      df <- data.frame(
        gene = if ("geneID" %in% colnames(res_df)) res_df$geneID else rownames(res_df),
        log2FoldChange = res_df[[lfc_col]],
        padj = padj,
        stringsAsFactors = FALSE
      )
      df$neglog10padj <- -log10(df$padj)
      df$signif <- ifelse(df$padj < 0.05 & abs(df$log2FoldChange) > 1, "significant", "ns")

      volcano_cols <- c(significant = "#E15759", ns = "#2B2D42")
      out$volcano <- ggplot2::ggplot(df, ggplot2::aes(x = log2FoldChange, y = neglog10padj)) +
        ggplot2::geom_hline(yintercept = -log10(0.05), color = "#8A8A85", linewidth = 0.3) +
        ggplot2::geom_vline(xintercept = c(-1, 1), color = "#8A8A85", linewidth = 0.3) +
        ggplot2::geom_point(
          ggplot2::aes(color = signif),
          size = 1.4,
          alpha = 0.9
        ) +
        ggplot2::scale_color_manual(values = volcano_cols) +
        ggplot2::labs(x = "log2 fold change", y = "-log10(adj. p-value)") +
        .recordseq_theme_scatter()
    }
  }

  out
}
