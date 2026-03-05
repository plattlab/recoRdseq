#' Return z-score standardized values
#'
#' Calculates z-score standardized values for a numeric vector or matrix,
#' using either the mean or median as the measure of central tendency.
#'
#' @param x A numeric vector or matrix.
#' @param method The standardization method: \code{"mean"} (default) uses
#'   \eqn{(x - \bar{x}) / sd(x)}; \code{"median"} uses the median absolute
#'   deviation (MAD) for robustness to outliers.
#' @return A numeric vector or matrix of z-score standardized values.
#' @examples
#' zscorestandardize(c(1, 2, 3, 4, 5))
#' zscorestandardize(c(1, 2, 3, 4, 5), method = "median")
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

#' @param sample_metadata A data frame containing metadata for the samples in
#' the data matrix.
#' @param group_by Optional character vector of column names to define
#'   replicate groups. If \code{NULL}, non-numeric metadata columns with
#'   repeated values are used.
#' @return A vector of unique integer identifiers for each replicate group.
#' @noRd
.findreplicates <- function(sample_metadata, group_by = NULL) {
    if (!is.data.frame(sample_metadata)) {
        sample_metadata <- as.data.frame(sample_metadata,
            stringsAsFactors = FALSE)
    }
    if (nrow(sample_metadata) == 0) {
        return(integer(0))
    }

    if (is.null(group_by)) {
        group_by <- colnames(sample_metadata)[vapply(sample_metadata,
            function(col) {
            if (is.numeric(col) || is.integer(col)) {
                return(FALSE)
            }
            n_unique <- length(unique(col))
            n_unique < nrow(sample_metadata)
        }, logical(1))]
    } else {
        if (!is.character(group_by) || length(group_by) == 0) {
            stop("group_by must be NULL or a non-empty character vector")
        }
        missing_cols <- setdiff(group_by, colnames(sample_metadata))
        if (length(missing_cols) > 0) {
            stop(
                "group_by columns not found in metadata: ",
                paste(missing_cols, collapse = ", ")
            )
        }
    }

    if (length(group_by) == 0) {
        warning("No suitable replicate columns found in metadata; skipping outlier detection")
        replicates <- seq_len(nrow(sample_metadata))
        attr(replicates, "group_by") <- character(0)
        return(replicates)
    }

    rep_df <- sample_metadata[, group_by, drop = FALSE]
    rep_df[] <- lapply(rep_df, function(x) {
        as.character(ifelse(is.na(x), "NA", x))
    })

    collapsed <- apply(rep_df, 1, paste, collapse = "|")
    unique_meta <- unique(collapsed)
    map_sample_metadata <- stats::setNames(seq_along(unique_meta), unique_meta)
    replicates <- unname(map_sample_metadata[collapsed])
    attr(replicates, "group_by") <- group_by
    replicates
}

.read_sample_table <- function(path) {
    tab <- utils::read.delim(path,
        header = TRUE,
        check.names = FALSE,
        stringsAsFactors = FALSE
    )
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
        values <- as.character(mat)
        trimmed <- trimws(values)
        missing <- is.na(trimmed)
        numeric_like <- grepl(
            "^[+-]?(?:\\d+\\.?\\d*|\\.\\d+)(?:[eE][+-]?\\d+)?$",
            trimmed
        )
        numeric_like[missing] <- FALSE
        non_numeric <- !missing & !numeric_like

        mat_numeric <- rep(NA_real_, length(trimmed))
        if (any(numeric_like)) {
            mat_numeric[numeric_like] <- as.numeric(trimmed[numeric_like])
        }
        dim(mat_numeric) <- dim(mat)
        dimnames(mat_numeric) <- dimnames(mat)
        mat <- mat_numeric

        if (any(non_numeric)) {
            warning("NAs introduced while coercing ", context, " to numeric")
        }
    }
    mat
}

.read_counts_matrix <- function(path) {
    raw <- utils::read.delim(path,
        header = TRUE,
        check.names = FALSE,
        stringsAsFactors = FALSE
    )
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

    annotation_cols <- intersect(colnames(raw), c("Chr", "Start", "End",
        "Strand", "Length"))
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

.set_rec_metadata <- function(rec, key, value) {
    md <- S4Vectors::metadata(rec)
    if (is.null(md)) {
        md <- list()
    }
    md[[key]] <- value
    S4Vectors::metadata(rec) <- md
    rec
}

#' Compare group-level median expression distributions
#'
#' Computes complementary distribution-similarity diagnostics for two
#' gene-level median expression vectors. The Kolmogorov-Smirnov (KS) statistic
#' captures the maximum gap between the two empirical cumulative distribution
#' functions, while the first-order Wasserstein distance (\eqn{L_1} earth
#' mover's distance) captures the average shift after sorting the two median
#' vectors. In practice, KS is useful for spotting the largest local mismatch
#' and the Wasserstein distance is useful for spotting a broader average shift.
#'
#' Non-finite entries are removed pairwise before either metric is computed. If
#' fewer than two paired observations remain, both metrics are returned as
#' \code{NA_real_}. For the log2-scale normalization outputs used throughout
#' \pkg{recoRdseq}, \code{emd_l1 > 0.3} indicates an average shift larger than
#' approximately \eqn{2^{0.3} \approx 1.23}-fold on the original scale.
#'
#' @param group_a_medians A numeric vector of gene-level median expression
#'   values for group A.
#' @param group_b_medians A numeric vector of gene-level median expression
#'   values for group B.
#'
#' @return A named numeric vector with entries \code{ks_statistic} and
#'   \code{emd_l1}.
#'
#' @examples
#' group_a_medians <- c(1, 2, 3, 4)
#' group_b_medians <- c(1, 2, 3, 4)
#' distributionSimilarityMetrics(group_a_medians, group_b_medians)
#' @export
distributionSimilarityMetrics <- function(group_a_medians,
                                          group_b_medians) {
    if (!is.numeric(group_a_medians) || !is.numeric(group_b_medians)) {
        stop("group_a_medians and group_b_medians must both be numeric")
    }
    if (length(group_a_medians) != length(group_b_medians)) {
        stop("group_a_medians and group_b_medians must have the same length")
    }

    keep <- is.finite(group_a_medians) & is.finite(group_b_medians)
    if (sum(keep) < 2) {
        return(c(ks_statistic = NA_real_, emd_l1 = NA_real_))
    }

    group_a_medians <- group_a_medians[keep]
    group_b_medians <- group_b_medians[keep]

    ks <- stats::ks.test(group_a_medians, group_b_medians)
    c(
        ks_statistic = unname(ks$statistic),
        emd_l1 = mean(abs(sort(group_a_medians) - sort(group_b_medians)))
    )
}

.format_distribution_warning <- function(pair,
                                         ks_statistic,
                                         ks_threshold,
                                         emd_l1,
                                         emd_threshold) {
    paste0(
        pair[1], " vs ", pair[2],
        ": KS=", sprintf("%.3f", ks_statistic),
        " (threshold=", sprintf("%.3f", ks_threshold), ")",
        ", EMD=", sprintf("%.3f", emd_l1),
        " (threshold=", sprintf("%.3f", emd_threshold), ")"
    )
}

.distribution_warning_prefix <- function(method = NULL) {
    if (is.null(method)) {
        return("Distributional similarity warning after normalization: ")
    }
    paste0("Distributional similarity warning after normalization (", method,
        "): ")
}

.ks_warn_by_group <- function(data,
                              sample_metadata,
                              ks_threshold = 0.25,
                              emd_threshold = 0.3,
                              method = NULL,
                              group_col = NULL) {
    if (is.null(sample_metadata) || nrow(sample_metadata) == 0 || ncol(sample_metadata) == 0) {
        return(invisible(NULL))
    }
    if (!is.data.frame(sample_metadata)) {
        sample_metadata <- as.data.frame(sample_metadata)
    }
    if (is.null(group_col)) {
        group_col <- colnames(sample_metadata)[1]
    }
    if (!(group_col %in% colnames(sample_metadata))) {
        stop("group_col not found in metadata: ", group_col)
    }
    groups <- as.factor(sample_metadata[[group_col]])
    if (length(levels(groups)) < 2) {
        return(invisible(NULL))
    }
    combos <- utils::combn(levels(groups), 2, simplify = FALSE)
    data <- as.matrix(data)
    warning_lines <- vapply(combos, function(pair) {
        idx1 <- which(groups == pair[1])
        idx2 <- which(groups == pair[2])
        if (length(idx1) == 0 || length(idx2) == 0) {
            return(NA_character_)
        }
        vec1 <- matrixStats::rowMedians(as.matrix(data[, idx1, drop = FALSE]))
        vec2 <- matrixStats::rowMedians(as.matrix(data[, idx2, drop = FALSE]))
        metrics <- distributionSimilarityMetrics(vec1, vec2)
        ks_statistic <- metrics[["ks_statistic"]]
        emd_l1 <- metrics[["emd_l1"]]
        if (!(is.finite(ks_statistic) && ks_statistic > ks_threshold) &&
            !(is.finite(emd_l1) && emd_l1 > emd_threshold)) {
            return(NA_character_)
        }
        .format_distribution_warning(pair, ks_statistic, ks_threshold, emd_l1,
            emd_threshold)
    }, character(1))
    warning_lines <- warning_lines[!is.na(warning_lines)]
    if (length(warning_lines) > 0) {
        warning(.distribution_warning_prefix(method), paste(warning_lines,
            collapse = "; "), call. = FALSE)
    }
    invisible(NULL)
}

.removeOutliers <- function(rec,
                            max_z_score = 3,
                            method = "median",
                            group_by = NULL,
                            min_replicates = 3,
                            drop_direction = c("low", "both"),
                            min_deficit_fraction = 0.25) {
    drop_direction <- match.arg(drop_direction)
    if (!is.numeric(min_deficit_fraction) ||
        length(min_deficit_fraction) != 1 ||
        is.na(min_deficit_fraction) ||
        min_deficit_fraction < 0 ||
        min_deficit_fraction > 1) {
        stop("min_deficit_fraction must be a single numeric value between 0 and 1")
    }
    data <- SummarizedExperiment::assay(rec, "genomeCounts")
    sample_metadata <- SummarizedExperiment::colData(rec)

    if (!is.data.frame(sample_metadata)) {
        sample_metadata <- as.data.frame(sample_metadata)
    }
    sample_names <- colnames(data)
    metadata_names <- rownames(sample_metadata)
    if (is.null(sample_names)) {
        sample_names <- character(0)
    }
    if (is.null(metadata_names)) {
        metadata_names <- character(0)
    }

    if (length(sample_names) == 0 || length(metadata_names) == 0) {
        rec <- .set_rec_metadata(rec, "outliers", character(0))
        rec <- .set_rec_metadata(
            rec,
            "outlier_group_by",
            if (is.null(group_by)) character(0) else group_by
        )
        rec <- .set_rec_metadata(rec, "outlier_detection", list(
            method = method,
            outlier_z_threshold = max_z_score,
            min_replicates = min_replicates,
            outlier_side = drop_direction,
            min_deficit_fraction = min_deficit_fraction
        ))
        return(rec)
    }

    if (!identical(metadata_names, sample_names)) {
        common <- intersect(metadata_names, sample_names)
        if (length(common) == 0) {
            stop("No overlapping sample names between data and metadata")
        }
        data <- data[, common, drop = FALSE]
        sample_metadata <- sample_metadata[common, , drop = FALSE]
        rec <- rec[, common, drop = FALSE]
    }
    if (nrow(sample_metadata) == 0) {
        rec <- .set_rec_metadata(rec, "outliers", character(0))
        rec <- .set_rec_metadata(rec, "outlier_group_by", character(0))
        rec <- .set_rec_metadata(rec, "outlier_detection", list(
            method = method,
            outlier_z_threshold = max_z_score,
            min_replicates = min_replicates,
            outlier_side = drop_direction,
            min_deficit_fraction = min_deficit_fraction
        ))
        return(rec)
    }

    if (!identical(colnames(data), rownames(sample_metadata))) {
        common <- intersect(colnames(data), rownames(sample_metadata))
        if (length(common) == 0) {
            stop("No overlapping sample names between counts and metadata")
        }
        rec <- rec[, common, drop = FALSE]
        data <- SummarizedExperiment::assay(rec, "genomeCounts")
        sample_metadata <- as.data.frame(SummarizedExperiment::colData(rec))
    }

    replicates <- .findreplicates(sample_metadata, group_by = group_by)
    group_by_used <- attr(replicates, "group_by")
    if (length(replicates) != ncol(data)) {
        stop("Replicate grouping did not align with sample columns")
    }

    group_sizes <- table(replicates)
    usable_groups <- as.integer(names(group_sizes[group_sizes >= min_replicates]))
    lib_sizes <- colSums(data)
    Z <- rep(NA_real_, length(lib_sizes))
    names(Z) <- colnames(data)
    for (rep in usable_groups) {
        idx <- which(replicates == rep)
        Z[idx] <- zscorestandardize(lib_sizes[idx], method)
    }
    Z[is.na(Z) | !is.finite(Z)] <- 0

    low_candidates <- which(Z < (-abs(max_z_score)) & replicates %in% usable_groups)
    if (length(low_candidates) > 0) {
        group_means <- tapply(lib_sizes, replicates, mean, na.rm = TRUE)
        low_candidates <- low_candidates[vapply(low_candidates, function(i) {
            rep_id <- as.character(replicates[i])
            group_mean <- group_means[[rep_id]]
            if (!is.finite(group_mean) || group_mean <= 0) {
                return(FALSE)
            }
            deficit <- (group_mean - lib_sizes[i]) / group_mean
            deficit >= min_deficit_fraction
        }, logical(1))]
    }

    high_candidates <- integer(0)
    if (drop_direction == "both") {
        high_candidates <- which(Z > abs(max_z_score) & replicates %in% usable_groups)
    }
    k <- sort(unique(c(low_candidates, high_candidates)))

    outlier_samples <- colnames(data)[k]
    if (length(k) > 0) {
        rec <- rec[, -k, drop = FALSE]
    }
    rec <- .set_rec_metadata(rec, "outliers", outlier_samples)
    rec <- .set_rec_metadata(rec, "outlier_group_by", group_by_used)
    rec <- .set_rec_metadata(rec, "outlier_detection", list(
        method = method,
        outlier_z_threshold = max_z_score,
        min_replicates = min_replicates,
        outlier_side = drop_direction,
        min_deficit_fraction = min_deficit_fraction
    ))

    return(rec)
}

#' Create SummarizedExperiment Object
#'
#' Reads genome counts, metadata, and optionally summary statistics and plasmid
#' counts, returning a
#' \link[SummarizedExperiment:SummarizedExperiment-class]{SummarizedExperiment}
#' with \code{genomeCounts}
#' as the primary assay. Plasmid counts are stored in \code{metadata()} and
#' added as a second assay only when their feature rows match those of
#' \code{genomeCounts}.
#'
#' @param genome_counts Path to the genome counts file (tab-delimited), or a
#'   directory containing \file{genomeCounts.txt} and related inputs.
#' @param sample_metadata Metadata as a \code{data.frame} (rownames are sample
#' names),
#'   or a path to a metadata file. May be omitted when \code{genomeCounts} is a
#'   directory that contains a metadata file.
#' @param sample_summary Optional path to a per-sample summary statistics file.
#' @param plasmid_counts Optional path to a plasmid counts file.
#' @return A
#' \link[SummarizedExperiment:SummarizedExperiment-class]{SummarizedExperiment}
#' containing genome counts as
#'   assays and metadata as \code{colData}.
#' @examples
#' input_dir <- system.file("extdata", package = "recoRdseq")
#' rec <- recoRdseq.input(input_dir)
#' rec
#' @export
recoRdseq.input <- function(genome_counts,
                            sample_metadata = NULL,
                            sample_summary = NULL,
                            plasmid_counts = NULL) {
    # Convenience: if 'genome_counts' is a directory, attempt to discover
    # standard filenames.
    if (dir.exists(genome_counts)) {
        input_dir <- genome_counts
        candidates <- list(
            genomeCounts = c("genomeCounts.txt", "genomeCounts.tsv",
                "genome_counts.txt", "genome_counts.tsv"),
            metaData = c("metaData.txt", "metadata.txt", "meta_data.txt"),
            summaryStats = c("summaryStats.txt", "summary_stats.txt"),
            plasmidCounts = c("plasmidCounts.txt", "plasmidCounts.tsv",
                "plasmid_counts.txt", "plasmid_counts.tsv")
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

        genome_counts <- pick_file(candidates$genomeCounts)
        if (is.null(genome_counts)) {
            stop("Could not find genome counts in directory: ", input_dir)
        }
        if (is.null(sample_metadata)) {
            sample_metadata <- pick_file(candidates$metaData)
        }
        if (is.null(sample_metadata)) {
            stop("Could not find sample metadata in directory (or sample_metadata not provided): ", input_dir)
        }
        if (is.null(sample_summary)) {
            sample_summary <- pick_file(candidates$summaryStats)
        }
        if (is.null(plasmid_counts)) {
            plasmid_counts <- pick_file(candidates$plasmidCounts)
        }
    }

    if (missing(genome_counts) || is.null(genome_counts)) {
        stop("genome_counts must be a file path, or a directory containing genomeCounts.txt")
    }
    if (is.null(sample_metadata)) {
        stop("sample_metadata must be provided (file path) or present in the input directory")
    }

    genome <- .read_counts_matrix(genome_counts)
    meta <- if (is.character(sample_metadata) && length(sample_metadata) == 1) {
        .read_sample_table(sample_metadata)
    } else {
        .normalize_sample_table(sample_metadata)
    }

    summary <- NULL
    if (!is.null(sample_summary)) {
        summary <- if (is.character(sample_summary) && length(sample_summary) == 1) {
            .read_sample_table(sample_summary)
        } else {
            .normalize_sample_table(sample_summary)
        }
    }

    plasmid <- NULL
    if (!is.null(plasmid_counts)) {
        plasmid <- if (is.character(plasmid_counts) && length(plasmid_counts) == 1) {
            .read_counts_matrix(plasmid_counts)
        } else {
            list(
                counts = .coerce_numeric_matrix(plasmid_counts,
                    context = "plasmid_counts"),
                row_data = data.frame(row.names = rownames(plasmid_counts))
            )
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
        warning("Dropping genome count samples not in metadata: ",
            paste(dropped_genome, collapse = ", "))
    }
    dropped_meta <- setdiff(rownames(meta), sample_names)
    if (length(dropped_meta) > 0) {
        warning("Dropping metadata samples not in counts: ", paste(dropped_meta,
            collapse = ", "))
    }
    if (!is.null(summary)) {
        dropped_summary <- setdiff(rownames(summary), sample_names)
        if (length(dropped_summary) > 0) {
            warning(
                "Dropping summaryStats samples not in counts/metadata: ",
                paste(dropped_summary, collapse = ", ")
            )
        }
    }
    if (!is.null(plasmid)) {
        dropped_plasmid <- setdiff(colnames(plasmid$counts), sample_names)
        if (length(dropped_plasmid) > 0) {
            warning(
                "Dropping plasmid count samples not in counts/metadata: ",
                paste(dropped_plasmid, collapse = ", ")
            )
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
        rec <- .set_rec_metadata(rec, "plasmidCounts", plasmid$counts)
        rec <- .set_rec_metadata(rec, "plasmidRowData", plasmid$row_data)
        if (identical(rownames(plasmid$counts), rownames(genome$counts))) {
            SummarizedExperiment::assays(rec)[["plasmidCounts"]] <- plasmid$counts
        }
    }

    return(rec)
}

#' Preprocess data for Record-seq analysis
#'
#' Filters lowly expressed features, removes samples with insufficient counts,
#' and performs z-score-based outlier detection within each replicate group.
#'
#' @param recordseq_data A
#' \link[SummarizedExperiment:SummarizedExperiment-class]{SummarizedExperiment}
#' containing a
#'   \code{genomeCounts} assay.
#' @param min_sample_counts Minimum cumulative counts per sample; samples
#'   below this threshold are removed (default: 5000).
#' @param remove_low_count_feature_percent Percentage of features to remove
#' based on
#'   lowest total expression. \code{NULL} (default) retains all features with
#'   at least one count. Features with all-zero counts are always removed.
#' @param outlier_z_threshold Maximum z-score threshold for outlier detection
#'   (default: 3). Samples whose library size deviates by more than this within
#'   their replicate group are flagged.
#' @param group_by Optional character vector of \code{colData} columns used
#'   to define replicate groups for outlier detection. If \code{NULL}, suitable
#'   non-numeric metadata columns are selected automatically.
#' @param outlier_z_method Z-score standardization method used for outlier
#'   detection: \code{"median"} (default) or \code{"mean"}.
#' @param outlier_side Direction of outlier removal: \code{"low"} (default)
#'   removes low-depth outliers only, while \code{"both"} removes both tails.
#' @param min_samples_per_group Minimum replicate-group size required for
#'   outlier detection (default: 3).
#' @param outlier_min_deficit_fraction Minimum relative deficit (default:
#'   \code{0.25}) required for low-depth outlier removal, computed as
#'   \eqn{(\mu_{group} - x_{sample}) / \mu_{group}}. Set to \code{0} to disable
#'   this additional gate.
#' @return A filtered
#' \link[SummarizedExperiment:SummarizedExperiment-class]{SummarizedExperiment}.
#' Removed sample names
#'   are stored in \code{S4Vectors::metadata(rec)$outliers}.
#' @examples
#' input_dir <- system.file("extdata", package = "recoRdseq")
#' rec <- recoRdseq.input(input_dir)
#' rec_pp <- recoRdseq.preprocess(rec, min_sample_counts = 1000)
#' @export
.keep_features_by_threshold <- function(data,
    remove_low_count_feature_percent = NULL) {
    nonzero_features <- rowSums(data > 0, na.rm = TRUE) > 0
    if (is.null(remove_low_count_feature_percent)) {
        return(nonzero_features)
    }
    if (!is.numeric(remove_low_count_feature_percent) ||
        remove_low_count_feature_percent < 0 ||
        remove_low_count_feature_percent > 100) {
        stop("remove_low_count_feature_percent must be between 0 and 100")
    }
    row_sums <- rowSums(data)
    quantile_value <- stats::quantile(row_sums,
        probs = remove_low_count_feature_percent / 100)
    (row_sums > quantile_value) & nonzero_features
}

.low_count_sample_indices <- function(recordseq_data, min_sample_counts) {
    idx <- which(colSums(SummarizedExperiment::assay(recordseq_data,
        "genomeCounts")) < min_sample_counts)
    for (assay_name in SummarizedExperiment::assayNames(recordseq_data)) {
        assay_data <- SummarizedExperiment::assay(recordseq_data, assay_name)
        idx <- union(idx, which(colSums(assay_data) < min_sample_counts))
    }
    idx
}

recoRdseq.preprocess <- function(recordseq_data,
                                 min_sample_counts = 5000,
                                 remove_low_count_feature_percent = NULL,
                                 outlier_z_threshold = 3,
                                 group_by = NULL,
                                 outlier_z_method = "median",
                                 outlier_side = c("low", "both"),
                                 min_samples_per_group = 3,
                                 outlier_min_deficit_fraction = 0.25) {
    outlier_side <- match.arg(outlier_side)
    if (!inherits(recordseq_data, "SummarizedExperiment")) {
        stop("recordseq_data must be a SummarizedExperiment")
    }
    data <- SummarizedExperiment::assay(recordseq_data, "genomeCounts")
    keep_genes <- .keep_features_by_threshold(data,
        remove_low_count_feature_percent)
    recordseq_data <- recordseq_data[keep_genes, , drop = FALSE]
    sample_idx <- .low_count_sample_indices(recordseq_data, min_sample_counts)
    if (length(sample_idx) > 0) {
        recordseq_data <- recordseq_data[, -sample_idx, drop = FALSE]
    }
    recordseq_data <- .removeOutliers(
        recordseq_data,
        max_z_score = outlier_z_threshold,
        method = outlier_z_method,
        group_by = group_by,
        min_replicates = min_samples_per_group,
        drop_direction = outlier_side,
        min_deficit_fraction = outlier_min_deficit_fraction
    )

    return(recordseq_data)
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
        idx <- grep("rt[-_ ]?cas1", rownames(plasmid_counts),
            ignore.case = TRUE)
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
#' Normalizes and/or transforms count data using the specified method, storing
#' the result in the \code{normCounts} assay of the returned
#' \link[SummarizedExperiment:SummarizedExperiment-class]{SummarizedExperiment}.
#' A Kolmogorov-Smirnov (KS) statistic and a first-order Wasserstein distance
#' (\eqn{L_1} earth mover's distance) are computed across experimental groups
#' (defined by \code{normalize_by}, or the first metadata column when
#' \code{normalize_by} is \code{NULL}) using the per-gene group medians. The KS
#' statistic captures the largest distributional gap, while the Wasserstein
#' distance captures the average shift across the full set of gene medians. A
#' warning is issued if any group pair exceeds either threshold (KS > 0.25 or
#' EMD > 0.3). Because all normalization paths in \pkg{recoRdseq} return
#' log2-scale data, \code{EMD > 0.3} means the sorted group-median profiles
#' differ by more than \eqn{2^{0.3} \approx 1.23}-fold on average.
#'
#' @param recordseq_data A counts matrix (\code{data.frame} or \code{matrix};
#' rows =
#' features, columns = samples) or a
#' \link[SummarizedExperiment:SummarizedExperiment-class]{SummarizedExperiment}
#'   containing a \code{genomeCounts} assay.
#' @param sample_metadata A \code{data.frame} of sample metadata (rows =
#' samples,
#'   columns = metadata factors). Required for \code{"rlog"},
#'   \code{"vst"}, and \code{"sizeFactorNorm"} transformations. Ignored when
#' \code{recordseq_data} is a
#' \link[SummarizedExperiment:SummarizedExperiment-class]{SummarizedExperiment}
#' (metadata is taken
#'   from \code{colData}).
#' @param method Normalization/transformation method. One of
#'   \code{"log2"}, \code{"rlog"} (default), \code{"vst"},
#'   \code{"sizeFactorNorm"}, \code{"tmm"}, \code{"thinCounts"},
#'   \code{"totalCount"}, \code{"rtcas1"}, or \code{"cas2"}. The
#'   \code{"rlog"} default is often effective for sparse data but may be slower
#'   for large datasets; \code{"vst"} is typically faster at scale.
#'   \code{"rlog"} values can also be negative, which may be unsuitable for some
#'   downstream methods expecting non-negative inputs.
#' @param normalize_by Group factor to normalize by and to use for
#'   distribution-similarity comparisons. Must be a column name in
#'   \code{sample_metadata}. If \code{NULL} (default), the first metadata
#'   column is used when available.
#' @return If \code{recordseq_data} is a
#' \link[SummarizedExperiment:SummarizedExperiment-class]{SummarizedExperiment},
#' returns
#'   the updated object with a \code{normCounts} assay added. Otherwise
#'   returns the transformed counts matrix.
#' @examples
#' input_dir <- system.file("extdata", package = "recoRdseq")
#' rec <- recoRdseq.input(input_dir)
#' rec_pp <- recoRdseq.preprocess(rec, min_sample_counts = 1000)
#' group_col <-
#' colnames(as.data.frame(SummarizedExperiment::colData(rec_pp)))[1]
#' rec_norm <- recoRdseq.transform(rec_pp, method = "totalCount", normalize_by
#' = group_col)
#' SummarizedExperiment::assayNames(rec_norm)
#' @export
recoRdseq.transform <- function(recordseq_data,
                                sample_metadata = NULL,
                                method = "rlog",
                                normalize_by = NULL) {
    rec <- NULL
    if (inherits(recordseq_data, "SummarizedExperiment")) {
        rec <- recordseq_data
        recordseq_data <- SummarizedExperiment::assay(rec, "genomeCounts")
        if (missing(sample_metadata) || is.null(sample_metadata)) {
            sample_metadata <- as.data.frame(SummarizedExperiment::colData(rec))
        }
    }

    recordseq_data <- .coerce_numeric_matrix(recordseq_data, context = "counts")

    if (!missing(sample_metadata) && !is.null(sample_metadata)) {
        if (!is.data.frame(sample_metadata)) {
            sample_metadata <- as.data.frame(sample_metadata)
        }
        if (!identical(rownames(sample_metadata), colnames(recordseq_data))) {
            common <- intersect(rownames(sample_metadata),
                colnames(recordseq_data))
            if (length(common) == 0) {
                stop("No overlapping sample names between counts and sample metadata")
            }
            recordseq_data <- recordseq_data[, common, drop = FALSE]
            sample_metadata <- sample_metadata[common, , drop = FALSE]
            if (!is.null(rec)) {
                rec <- rec[, common, drop = FALSE]
            }
        }
    }

    group_col <- NULL
    if (!missing(sample_metadata) && !is.null(sample_metadata) && ncol(sample_metadata) > 0) {
        group_col <- if (is.null(normalize_by)) colnames(sample_metadata)[1] else normalize_by
        if (!(group_col %in% colnames(sample_metadata))) {
            stop("normalize_by column not found in sample_metadata: ",
                group_col)
        }
    } else if (!is.null(normalize_by)) {
        stop("normalize_by provided but sample_metadata is missing or has no columns")
    }

    deseq_design <- if (!is.null(group_col)) paste0("~", group_col) else ~1

    transform_method <- tolower(method)
    if (transform_method == "log2") {
        data_transformed <- log2(recordseq_data + 1)
    } else if (transform_method == "rlog") {
        if (missing(sample_metadata) || is.null(sample_metadata)) {
            stop("sample_metadata is required for rlog transformation")
        }
        data_transformed <- .deseq(
            recordseq_data,
            sample_metadata,
            model_design = deseq_design,
            output = "rlog"
        )
    } else if (transform_method == "vst") {
        if (missing(sample_metadata) || is.null(sample_metadata)) {
            stop("sample_metadata is required for vst transformation")
        }
        data_transformed <- .deseq(
            recordseq_data,
            sample_metadata,
            model_design = deseq_design,
            output = "vst"
        )
    } else if (transform_method == "tmm") {
        data_transformed <- .tmm_norm(recordseq_data)
    } else if (transform_method == "thincounts") {
        minLibSize <- min(colSums(recordseq_data, na.rm = FALSE, dims = 1),
            na.rm = FALSE)
        data_transformed <- edgeR::thinCounts(recordseq_data, prob = NULL,
            target.size = minLibSize)
        data_transformed <- log2(data_transformed + 1)
    } else if (transform_method == "sizefactornorm") {
        if (missing(sample_metadata) || is.null(sample_metadata)) {
            stop("sample_metadata is required for sizeFactorNorm transformation")
        }
        data_transformed <- .deseq(
            recordseq_data,
            sample_metadata,
            model_design = deseq_design,
            output = "sizeFactorNorm"
        )
    } else if (transform_method == "totalcount") {
        data_transformed <- .total_count_norm(recordseq_data)
    } else if (transform_method %in% c("rtcas1", "cas2")) {
        if (is.null(rec)) {
            stop("RT-Cas1/Cas2 normalization requires a SummarizedExperiment input")
        }
        plasmid_counts <- .get_plasmid_counts(rec)
        data_transformed <- .rtcas_norm(recordseq_data, plasmid_counts,
            feature = transform_method)
    } else {
        stop("Unknown transformation method: ", method)
    }

    if (!missing(sample_metadata) && !is.null(sample_metadata)) {
        .ks_warn_by_group(
            data_transformed,
            sample_metadata,
            ks_threshold = 0.25,
            emd_threshold = 0.3,
            method = method,
            group_col = group_col
        )
    }

    if (!is.null(rec)) {
        SummarizedExperiment::assays(rec)[["normCounts"]] <- data_transformed
        rec <- .set_rec_metadata(rec, "normalization_method", method)
        return(rec)
    }

    data_transformed
}

.default_model_design <- function(sample_metadata) {
    if (ncol(sample_metadata) == 0) {
        return("~1")
    }
    paste0("~", colnames(sample_metadata)[1])
}

.align_model_inputs <- function(data, sample_metadata) {
    if (identical(rownames(sample_metadata), colnames(data))) {
        return(list(data = data, sample_metadata = sample_metadata))
    }
    common <- intersect(rownames(sample_metadata), colnames(data))
    if (length(common) == 0) {
        stop("No overlapping sample names between counts and metadata")
    }
    list(
        data = data[, common, drop = FALSE],
        sample_metadata = sample_metadata[common, , drop = FALSE]
    )
}

.prepare_model_inputs <- function(data, sample_metadata, model_design) {
    if (!is.data.frame(sample_metadata)) {
        sample_metadata <- as.data.frame(sample_metadata,
            stringsAsFactors = FALSE)
    }
    aligned <- .align_model_inputs(data, sample_metadata)
    data <- aligned$data
    sample_metadata <- aligned$sample_metadata
    colData <- as.data.frame(sample_metadata, stringsAsFactors = FALSE)
    char_cols <- vapply(colData, is.character, logical(1))
    colData[char_cols] <- lapply(colData[char_cols], as.factor)
    if (missing(model_design) || is.null(model_design)) {
        model_design <- .default_model_design(colData)
    }
    design_formula <- if (inherits(model_design, "formula")) {
        model_design
    } else {
        stats::as.formula(model_design)
    }
    design_vars <- all.vars(design_formula)
    missing_vars <- setdiff(design_vars, colnames(colData))
    if (length(missing_vars) > 0) {
        stop(
            "model_design contains unknown metadata columns: ",
            paste(missing_vars, collapse = ", ")
        )
    }
    keep <- rep(TRUE, nrow(colData))
    if (length(design_vars) > 0) {
        keep <- stats::complete.cases(colData[, design_vars, drop = FALSE])
    }
    if (!all(keep)) {
        warning(
            "Dropping ", sum(!keep),
            " samples with missing values in design variables: ",
            paste(design_vars, collapse = ", ")
        )
        colData <- colData[keep, , drop = FALSE]
        data <- data[, rownames(colData), drop = FALSE]
    }
    if (ncol(data) == 0 || nrow(colData) == 0) {
        stop("No samples left after aligning counts with design metadata")
    }

    list(data = data, colData = colData, design_formula = design_formula)
}

.pick_contrast_var <- function(colData, design_formula, contrast_var = NULL) {
    if (!is.null(contrast_var)) {
        if (!(contrast_var %in% colnames(colData))) {
            stop("contrast variable not found in metadata: ", contrast_var)
        }
        if (!(contrast_var %in% all.vars(design_formula))) {
            stop("contrast variable must be included in model_design: ",
                contrast_var)
        }
        n_groups <- length(unique(stats::na.omit(colData[[contrast_var]])))
        if (n_groups < 2) {
            stop("contrast variable must have at least two groups: ",
                contrast_var)
        }
        return(contrast_var)
    }

    design_terms <- all.vars(design_formula)
    candidates <- intersect(design_terms, colnames(colData))
    for (nm in candidates) {
        if (is.factor(colData[[nm]]) || is.character(colData[[nm]])) {
            if (length(unique(stats::na.omit(colData[[nm]]))) >= 2) {
                return(nm)
            }
        }
    }
    NULL
}

.normalize_coef_label <- function(x) {
    x <- tolower(gsub("[^[:alnum:]]+", ".", x))
    gsub("\\.+", ".", x)
}

.match_deseq_coef <- function(dds, contrast_var, numerator, denominator) {
    coef_names <- DESeq2::resultsNames(dds)
    exact <- c(
        paste0(contrast_var, "_", numerator, "_vs_", denominator),
        paste0(make.names(contrast_var), "_", make.names(numerator), "_vs_",
            make.names(denominator))
    )
    matched <- intersect(exact, coef_names)
    if (length(matched) > 0) {
        return(matched[1])
    }

    coef_norm <- .normalize_coef_label(coef_names)
    var_norm <- .normalize_coef_label(contrast_var)
    num_norm <- .normalize_coef_label(numerator)
    den_norm <- .normalize_coef_label(denominator)
    idx <- which(
        grepl(var_norm, coef_norm, fixed = TRUE) &
            grepl(num_norm, coef_norm, fixed = TRUE) &
            grepl(den_norm, coef_norm, fixed = TRUE)
    )
    if (length(idx) > 0) {
        return(coef_names[idx[1]])
    }
    NULL
}

.maybe_lfc_shrink <- function(dds,
                              res,
                              contrast_var,
                              numerator,
                              denominator,
                              apply_lfc_shrinkage) {
    if (!apply_lfc_shrinkage || !requireNamespace("apeglm", quietly = TRUE)) {
        return(res)
    }
    coef_name <- .match_deseq_coef(dds, contrast_var, numerator, denominator)
    if (is.null(coef_name)) {
        warning(
            "Could not map contrast ", numerator, " vs ", denominator,
            " to a DESeq2 coefficient; returning unshrunk log2 fold changes."
        )
        return(res)
    }
    DESeq2::lfcShrink(dds, coef = coef_name, type = "apeglm")
}

.deseq <- function(data,
                   sample_metadata,
                   model_design,
                   output = "result",
                   use_independent_filtering = TRUE,
                   apply_lfc_shrinkage = TRUE,
                   test = c("Wald", "LRT"),
                   lrt_reduced_model = ~1,
                   contrast_by = NULL) {
    test <- match.arg(test)
    model <- .prepare_model_inputs(data, sample_metadata, model_design)
    data <- model$data
    colData <- model$colData
    design_formula <- model$design_formula
    contrast_by <- .pick_contrast_var(colData, design_formula, contrast_by)

    count_data <- round(data)
    storage.mode(count_data) <- "integer"

    dds <- DESeq2::DESeqDataSetFromMatrix(
        countData = count_data,
        colData = colData,
        design = design_formula
    )

    if (test == "LRT") {
        reduced_formula <- if (inherits(lrt_reduced_model, "formula")) {
            lrt_reduced_model
        } else {
            stats::as.formula(lrt_reduced_model)
        }
        dds <- DESeq2::DESeq(
            dds,
            test = "LRT",
            reduced = reduced_formula,
            minReplicatesForReplace = Inf
        )
    } else {
        dds <- DESeq2::DESeq(
            dds,
            test = "Wald",
            minReplicatesForReplace = Inf
        )
    }

    if (output == "result") {
        if (test == "LRT") {
            res <- as.data.frame(
                DESeq2::results(dds,
                    independentFiltering = use_independent_filtering)
            )
        } else if (is.null(contrast_by)) {
            res <- as.data.frame(
                DESeq2::results(dds,
                    independentFiltering = use_independent_filtering)
            )
        } else {
            groups <- droplevels(as.factor(colData[[contrast_by]]))
            group_levels <- levels(groups)
            if (length(group_levels) < 2) {
                stop("contrast variable must have at least two groups: ",
                    contrast_by)
            }
            reference <- group_levels[1]
            comparisons <- group_levels[-1]
            if (length(comparisons) == 0) {
                stop("No non-reference levels available for contrast variable: ", contrast_by)
            }

            contrast_results <- vector("list", length(comparisons))
            names(contrast_results) <- comparisons
            for (i in seq_along(comparisons)) {
                lvl <- comparisons[i]
                res_tmp <- DESeq2::results(
                    dds,
                    contrast = c(contrast_by, lvl, reference),
                    independentFiltering = use_independent_filtering
                )
                res_tmp <- .maybe_lfc_shrink(
                    dds,
                    res_tmp,
                    contrast_var = contrast_by,
                    numerator = lvl,
                    denominator = reference,
                    apply_lfc_shrinkage = apply_lfc_shrinkage
                )
                contrast_results[[i]] <- as.data.frame(res_tmp)
            }

            primary_comp <- paste0(comparisons[1], "_vs_", reference)
            res <- contrast_results[[1]]
            res[[paste0("log2FoldChange.", primary_comp)]] <- res$log2FoldChange
            res[[paste0("pvalue.", primary_comp)]] <- res$pvalue
            res[[paste0("padj.", primary_comp)]] <- res$padj

            if (length(contrast_results) > 1) {
                for (i in 2:length(contrast_results)) {
                    comp <- paste0(comparisons[i], "_vs_", reference)
                    tmp <- contrast_results[[i]]
                    tmp <- tmp[rownames(res), , drop = FALSE]
                    res[[paste0("log2FoldChange.", comp)]] <- tmp$log2FoldChange
                    res[[paste0("pvalue.", comp)]] <- tmp$pvalue
                    res[[paste0("padj.", comp)]] <- tmp$padj
                }
            }
        }

        if ("padj" %in% colnames(res)) {
            res <- res[order(res$padj), , drop = FALSE]
        }
        b <- match(rownames(res), rownames(count_data))
        out <- data.frame(geneID = rownames(res), order = b, res,
            check.names = FALSE)
        out
    } else if (output == "rlog") {
        rld <- DESeq2::rlog(dds, blind = FALSE)
        as.data.frame(SummarizedExperiment::assay(rld))
    } else if (output == "vst") {
        vsd <- DESeq2::varianceStabilizingTransformation(dds, blind = FALSE)
        as.data.frame(SummarizedExperiment::assay(vsd))
    } else if (output == "sizeFactorNorm") {
        as.data.frame(SummarizedExperiment::assay(DESeq2::normTransform(dds)))
    } else {
        stop("Unknown DESeq2 output type: ", output)
    }
}

.resolve_edger_coefficient <- function(design_matrix, coefficient = NULL) {
    if (is.null(coefficient)) {
        coef_idx <- which(colnames(design_matrix) != "(Intercept)")
        if (length(coef_idx) == 0) {
            stop("No non-intercept coefficients available in edgeR design matrix")
        }
        if (length(coef_idx) > 1) {
            warning(
                "Multiple edgeR coefficients detected; using the first non-intercept coefficient: ",
                colnames(design_matrix)[coef_idx[1]]
            )
        }
        return(coef_idx[1])
    }
    if (is.character(coefficient)) {
        coef_idx <- match(coefficient, colnames(design_matrix))
        if (any(is.na(coef_idx))) {
            stop(
                "edgeR coefficient not found in design matrix: ",
                paste(coefficient[is.na(coef_idx)], collapse = ", ")
            )
        }
        return(coef_idx)
    }
    coef_idx <- as.integer(coefficient)
    if (any(is.na(coef_idx) | coef_idx < 1 | coef_idx > ncol(design_matrix))) {
        stop("edgeR coefficient index out of range")
    }
    coef_idx
}

.edger <- function(data,
                   sample_metadata,
                   model_design,
                   output = "result",
                   coefficient = NULL) {
    model <- .prepare_model_inputs(data, sample_metadata, model_design)
    data <- model$data
    colData <- model$colData
    design_formula <- model$design_formula

    design_matrix <- stats::model.matrix(design_formula, data = colData)
    y <- edgeR::DGEList(data)
    y <- edgeR::calcNormFactors(y, method = "TMMwzp")

    if (output == "result") {
        y <- edgeR::estimateDisp(y, design_matrix)
        fit <- edgeR::glmQLFit(y, design_matrix)
        coef_idx <- .resolve_edger_coefficient(design_matrix, coefficient)
        qlf <- edgeR::glmQLFTest(fit, coef = coef_idx)
        qlf <- qlf$table
        padj <- stats::p.adjust(qlf$PValue, method = "BH")
        qlf <- data.frame(qlf, padj)
        oe <- order(qlf[, "padj"])
        res <- qlf[oe, , drop = FALSE]
        baseMean <- rowMeans(t(t(data) / y$samples$norm.factors))
        b <- match(rownames(res), rownames(data))
        out <- data.frame(
            geneID = rownames(res),
            order = b,
            baseMean = baseMean[b],
            res,
            check.names = FALSE
        )
        out
    } else if (output == "tmm") {
        as.data.frame(edgeR::cpm(y))
    } else {
        stop("Unknown edgeR output type: ", output)
    }
}

.wilcoxon_test <- function(data,
                           metadata,
                           group,
                           exclude_percentile = 75,
                           pseudocount = 0.5,
                           n_permutations = 1000,
                           permutation_seed = 1L) {
    if (!is.data.frame(metadata) || !group %in% colnames(metadata)) {
        stop("Metadata must be a data frame with a valid group column.")
    }
    if (!is.numeric(exclude_percentile) ||
        length(exclude_percentile) != 1 ||
        exclude_percentile < 0 ||
        exclude_percentile > 100) {
        stop("exclude_percentile must be a single number between 0 and 100.")
    }
    if (!is.numeric(n_permutations) ||
        length(n_permutations) != 1 ||
        is.na(n_permutations) ||
        n_permutations < 1) {
        stop("n_permutations must be a single positive number.")
    }
    n_permutations <- as.integer(round(n_permutations))
    if (!is.null(permutation_seed) &&
        (!is.numeric(permutation_seed) || length(permutation_seed) != 1 || is.na(permutation_seed))) {
        stop("permutation_seed must be NULL or a single numeric value.")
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

    group_info <- factor(as.character(group_info),
        levels = unique(as.character(group_info)))
    group_levels <- levels(group_info)
    if (length(group_levels) != 2) {
        stop("Wilcoxon test requires exactly two groups in the specified group column.")
    }

    group1_indices <- which(group_info == group_levels[1])
    group2_indices <- which(group_info == group_levels[2])

    # Exclusion criterion on raw counts: find the globally sparser group and
    # exclude genes with all-zero counts in that group and low non-sparse
    # median rank.
    # A high-rank rescue keeps top-15%-rank genes in the non-sparse group unless
    # sparse-group detection is extremely shallow (<=20% non-zero entries).
    zero_frac1 <- mean(data[, group1_indices, drop = FALSE] == 0)
    zero_frac2 <- mean(data[, group2_indices, drop = FALSE] == 0)
    sparse_group <- if (zero_frac1 > zero_frac2) {
        group_levels[1]
    } else if (zero_frac2 > zero_frac1) {
        group_levels[2]
    } else {
        NA_character_
    }

    all_zero_g1 <- rowSums(data[, group1_indices,
        drop = FALSE] == 0) == length(group1_indices)
    all_zero_g2 <- rowSums(data[, group2_indices,
        drop = FALSE] == 0) == length(group2_indices)
    all_zero_both <- all_zero_g1 & all_zero_g2

    exclude <- all_zero_both
    exclude_reason <- rep(NA_character_, nrow(data))
    exclude_reason[all_zero_both] <- "all_zero_both_groups"
    sparse_detection_fraction <- NA_real_
    high_rank_rescue_threshold <- 0.85
    sparse_detection_min_for_rescue <- 0.20

    if (!is.na(sparse_group)) {
        if (sparse_group == group_levels[1]) {
            all_zero_sparse <- all_zero_g1
            all_zero_other <- all_zero_g2
            non_sparse_indices <- group2_indices
            sparse_detection_fraction <- 1 - zero_frac1
        } else {
            all_zero_sparse <- all_zero_g2
            all_zero_other <- all_zero_g1
            non_sparse_indices <- group1_indices
            sparse_detection_fraction <- 1 - zero_frac2
        }

        exclusive_zero_sparse <- all_zero_sparse & !all_zero_other
        gene_ranks <- matrixStats::colRanks(
            as.matrix(data),
            ties.method = "average",
            preserveShape = TRUE
        )
        if (nrow(gene_ranks) > 1) {
            gene_rank_percentiles <- (gene_ranks - 1) / (nrow(gene_ranks) - 1)
        } else {
            gene_rank_percentiles <- matrix(
                1,
                nrow = 1,
                ncol = ncol(gene_ranks),
                dimnames = dimnames(gene_ranks)
            )
        }
        other_rank_medians <- matrixStats::rowMedians(
            as.matrix(gene_rank_percentiles[, non_sparse_indices, drop = FALSE])
        )
        rank_threshold <- exclude_percentile / 100
        high_rank_non_sparse <- other_rank_medians >= high_rank_rescue_threshold
        allow_high_rank_rescue <- sparse_detection_fraction > sparse_detection_min_for_rescue
        rescue_high_rank <- exclusive_zero_sparse & high_rank_non_sparse & allow_high_rank_rescue
        exclude_sparse_threshold <- exclusive_zero_sparse &
            (other_rank_medians <= rank_threshold) &
            !rescue_high_rank
        exclude <- exclude | exclude_sparse_threshold
        exclude_sparse_high_no_rescue <- exclusive_zero_sparse &
            high_rank_non_sparse &
            !allow_high_rank_rescue &
            (other_rank_medians <= rank_threshold)
        exclude_sparse_low <- exclude_sparse_threshold & !exclude_sparse_high_no_rescue
        exclude_reason[exclude_sparse_low & is.na(exclude_reason)] <-
            paste0("exclusive_zero_in_sparse_group_low_other_median_rank_p",
                exclude_percentile)
        exclude_reason[exclude_sparse_high_no_rescue & is.na(exclude_reason)] <-
            paste0(
                "exclusive_zero_in_sparse_group_high_other_rank_but_sparse_detection_le",
                as.integer(100 * sparse_detection_min_for_rescue),
                "_p",
                exclude_percentile
            )
    }

    # Size-factor normalization (DESeq2), estimated after exclusion.
    genes_for_normalization <- which(!exclude)
    if (length(genes_for_normalization) == 0) {
        warning(
            "All genes met Wilcoxon exclusion criteria; estimating normalization factors using all genes."
        )
        genes_for_normalization <- seq_len(nrow(data))
    }

    norm_counts <- NULL
    tryCatch(
        {
            counts_int <- round(data[genes_for_normalization, , drop = FALSE])
            storage.mode(counts_int) <- "integer"
            dds <- DESeq2::DESeqDataSetFromMatrix(
                countData = counts_int,
                colData = data.frame(row.names = colnames(counts_int)),
                design = ~1
            )
            dds <- DESeq2::estimateSizeFactors(dds, type = "poscounts")
            size_factors <- DESeq2::sizeFactors(dds)
            if (any(!is.finite(size_factors)) || any(size_factors <= 0)) {
                stop("Invalid size factors estimated for Wilcoxon normalization.")
            }
            norm_counts <- sweep(data, 2, size_factors, "/")
        },
        error = function(e) {
            warning(
                "Failed DESeq2 size-factor normalization for Wilcoxon test; falling back to total-count scaling. ",
                "Reason: ", conditionMessage(e)
            )
        }
    )
    if (is.null(norm_counts)) {
        lib_sizes <- colSums(data[genes_for_normalization, , drop = FALSE])
        lib_sizes[!is.finite(lib_sizes) | lib_sizes <= 0] <- 1
        scale_factor <- stats::median(lib_sizes)
        if (!is.finite(scale_factor) || scale_factor <= 0) {
            scale_factor <- 1
        }
        norm_counts <- sweep(data, 2, lib_sizes, "/") * scale_factor
    }

    median_group1 <- matrixStats::rowMedians(as.matrix(norm_counts[,
        group1_indices, drop = FALSE]))
    median_group2 <- matrixStats::rowMedians(as.matrix(norm_counts[,
        group2_indices, drop = FALSE]))
    log2_fold_change <- log2(median_group2 + pseudocount) - log2(median_group1 + pseudocount)

    p_values <- rep(NA_real_, nrow(norm_counts))
    p_wilcox_raw <- rep(NA_real_, nrow(norm_counts))
    permutation_mode <- NA_character_
    permutations_used <- NA_integer_
    tested <- which(!exclude)

    if (length(tested) > 0) {
        # Single Wilcoxon strategy:
        # 1) within-sample rank transform of normalized counts to [0, 1]
        # 2) Wilcoxon rank-sum statistic per feature
        # 3) shared-label permutation calibration reused across all features
        transformed <- matrix(
            0,
            nrow = nrow(norm_counts),
            ncol = ncol(norm_counts),
            dimnames = dimnames(norm_counts)
        )
        for (j in seq_len(ncol(norm_counts))) {
            ranks_j <- rank(norm_counts[, j], ties.method = "average")
            rank_min <- min(ranks_j)
            rank_max <- max(ranks_j)
            if (rank_max > rank_min) {
                transformed[, j] <- (ranks_j - rank_min) / (rank_max - rank_min)
            } else {
                transformed[, j] <- 0
            }
        }
        transformed[transformed < 0] <- 0
        transformed[transformed > 1] <- 1

        n_samples <- ncol(transformed)
        n_group2 <- length(group2_indices)
        obs_group2 <- sort(group2_indices)

        rank_mat <- matrixStats::rowRanks(
            as.matrix(transformed[tested, , drop = FALSE]),
            ties.method = "average",
            preserveShape = TRUE
        )
        obs_w <- rowSums(rank_mat[, group2_indices, drop = FALSE])
        mu_w <- n_group2 * (n_samples + 1) / 2
        obs_dev <- abs(obs_w - mu_w)

        total_labelings <- choose(n_samples, n_group2)
        use_exact <- is.finite(total_labelings) && (total_labelings <= (n_permutations + 1))

        if (use_exact) {
            permutation_mode <- "exact"
            all_group2_sets <- utils::combn(n_samples, n_group2)
            keep_cols <- apply(all_group2_sets, 2, function(idx) {
                !identical(as.integer(idx), obs_group2)
            })
            perm_group2 <- all_group2_sets[, keep_cols, drop = FALSE]
        } else {
            permutation_mode <- "sampled"
            perm_sampler <- function() {
                sort(sample.int(n_samples, size = n_group2, replace = FALSE))
            }
            perm_group2 <- if (is.null(permutation_seed)) {
                replicate(n_permutations, perm_sampler())
            } else {
                withr::with_seed(
                    as.integer(permutation_seed),
                    replicate(n_permutations, perm_sampler())
                )
            }
            if (is.null(dim(perm_group2))) {
                perm_group2 <- matrix(perm_group2, nrow = n_group2, ncol = 1)
            }
            keep_cols <- apply(perm_group2, 2, function(idx) {
                !identical(as.integer(idx), obs_group2)
            })
            perm_group2 <- perm_group2[, keep_cols, drop = FALSE]
        }

        permutations_used <- ncol(perm_group2)
        if (permutations_used > 0) {
            perm_indicator <- matrix(0, nrow = n_samples,
                ncol = permutations_used)
            for (b in seq_len(permutations_used)) {
                perm_indicator[perm_group2[, b], b] <- 1
            }
            perm_w <- rank_mat %*% perm_indicator
            tol <- sqrt(.Machine$double.eps)
            extreme_counts <- rowSums(abs(perm_w - mu_w) >= (obs_dev - tol))
            p_values[tested] <- (extreme_counts + 1) / (permutations_used + 1)
        } else {
            p_values[tested] <- 1
        }

        for (i in tested) {
            p_wilcox_raw[i] <- stats::wilcox.test(
                transformed[i, group1_indices],
                transformed[i, group2_indices],
                exact = FALSE
            )$p.value
        }
    }

    padj <- rep(NA_real_, length(p_values))
    if (length(tested) > 0) {
        padj[tested] <- stats::p.adjust(p_values[tested], method = "BH")
    }

    results_df <- data.frame(
        geneID = rownames(norm_counts),
        log2FoldChange = log2_fold_change,
        p.value.raw_wilcox = p_wilcox_raw,
        p.value = p_values,
        padj = padj,
        excluded = exclude,
        exclude_reason = exclude_reason,
        stringsAsFactors = FALSE
    )
    if ("padj" %in% colnames(results_df)) {
        oe <- order(results_df$padj, na.last = TRUE)
        results_df <- results_df[oe, , drop = FALSE]
    }
    attr(results_df, "sparse_group") <- sparse_group
    attr(results_df, "sparse_group_zero_fraction") <- c(
        stats::setNames(zero_frac1, group_levels[1]),
        stats::setNames(zero_frac2, group_levels[2])
    )
    attr(results_df,
        "sparse_group_detection_fraction") <- sparse_detection_fraction
    attr(results_df, "exclude_percentile") <- exclude_percentile
    attr(results_df,
        "high_rank_rescue_percentile") <- 100 * high_rank_rescue_threshold
    attr(results_df,
        "high_rank_rescue_min_sparse_detection") <- sparse_detection_min_for_rescue
    attr(results_df, "wilcoxon_permutation_mode") <- permutation_mode
    attr(results_df, "wilcoxon_permutations_requested") <- n_permutations
    attr(results_df, "wilcoxon_permutations_used") <- permutations_used
    attr(results_df, "wilcoxon_permutation_seed") <- permutation_seed

    return(results_df)
}

#' Differential abundance analysis for Record-seq data
#'
#' Performs differential abundance analysis on the \code{genomeCounts} assay
#' of the input
#' \link[SummarizedExperiment:SummarizedExperiment-class]{SummarizedExperiment}
#' using one or more methods.
#' Results are stored in both \code{rowData} and \code{S4Vectors::metadata()}.
#'
#' @param recordseq_data A
#' \link[SummarizedExperiment:SummarizedExperiment-class]{SummarizedExperiment}
#' containing a
#'   \code{genomeCounts} assay and sample metadata in \code{colData}.
#' @param model_design A formula string beginning with \code{"~"} specifying
#'   the model design (e.g. \code{"~group"}). When omitted, the first
#'   column of \code{colData} is used.
#' @param de_methods Character vector specifying the DE method(s):
#' \code{"DESeq2"},
#'   \code{"edgeR"}, \code{"wilcoxon"}, or \code{"all"}. Multiple values may
#'   be supplied.
#' @param use_independent_filtering Logical; whether to use independent
#' filtering in
#'   DESeq2 results (default: \code{TRUE}).
#' @param wilcoxon_exclude_percentile Numeric (0-100); for the Wilcoxon test,
#'   genes that are all-zero in the globally sparse group are excluded when
#'   their median within-sample percentile rank in the non-sparse group is at
#'   or below this value divided by 100 (default: 75). Genes in the top 15\%
#'   rank band of the non-sparse group are retained as enrichment candidates
#'   unless the sparse group is extremely shallow (\eqn{\le}20\% detected).
#'   The higher default is a conservative choice that prioritizes robust
#'   true-hit calls in sparse data.
#' @param wilcoxon_n_permutations Integer; number of shared label permutations
#'   used for permutation calibration (default: 1000). If the
#'   number of unique labelings is smaller, exact enumeration is used.
#' @param wilcoxon_permutation_seed Optional integer seed for reproducible
#'   shared-label permutations (default: 1).
#' @param compare_by Optional metadata column used as the primary grouping
#'   variable for DESeq2 contrasts and the Wilcoxon test. If \code{NULL}, the
#'   first design variable with \eqn{\ge 2} groups is used.
#' @param deseq2_test DESeq2 test type: \code{"Wald"} (default) or
#'   \code{"LRT"}.
#' @param lrt_reduced_model Reduced formula used when \code{deseq2_test = "LRT"}
#'   (default: \code{~1}).
#' @param shrink_log2_fold_change Logical; apply \code{apeglm}-based log2
#' fold-change
#'   shrinkage when available for DESeq2 Wald contrasts (default: \code{TRUE}).
#' @param edger_coefficient Optional coefficient specification passed to
#'   \code{edgeR::glmQLFTest}. May be a numeric index or coefficient name.
#' @return The input
#' \link[SummarizedExperiment:SummarizedExperiment-class]{SummarizedExperiment}
#' with DE results appended
#'   to \code{rowData} and \code{S4Vectors::metadata()} under keys such as
#'   \code{DESeq2_results}, \code{edgeR_results}, and \code{wilcoxon_results}.
#'   Result tables are sorted by adjusted p-value (\code{padj}) in ascending
#'   order, with \code{NA} values placed last.
#' @examples
#' input_dir <- system.file("extdata", package = "recoRdseq")
#' rec <- recoRdseq.input(input_dir)
#' rec_pp <- recoRdseq.preprocess(rec, min_sample_counts = 1000)
#' if (requireNamespace("edgeR", quietly = TRUE)) {
#'     rec_de <- recoRdseq.DE(rec_pp, de_methods = "edgeR")
#'     head(S4Vectors::metadata(rec_de)$edgeR_results)
#' }
#' @export
recoRdseq.DE <- function(recordseq_data,
                         model_design = NULL,
                         de_methods = c("DESeq2", "edgeR", "wilcoxon"),
                         use_independent_filtering = TRUE,
                         wilcoxon_exclude_percentile = 75,
                         wilcoxon_n_permutations = 1000,
                         wilcoxon_permutation_seed = 1,
                         compare_by = NULL,
                         deseq2_test = c("Wald", "LRT"),
                         lrt_reduced_model = ~1,
                         shrink_log2_fold_change = TRUE,
                         edger_coefficient = NULL) {
    deseq2_test <- match.arg(deseq2_test)
    if (!is.numeric(wilcoxon_n_permutations) ||
        length(wilcoxon_n_permutations) != 1 ||
        is.na(wilcoxon_n_permutations) ||
        wilcoxon_n_permutations < 1) {
        stop("wilcoxon_n_permutations must be a single positive number.")
    }
    wilcoxon_n_permutations <- as.integer(round(wilcoxon_n_permutations))
    if (!is.null(wilcoxon_permutation_seed) &&
        (!is.numeric(wilcoxon_permutation_seed) ||
            length(wilcoxon_permutation_seed) != 1 ||
            is.na(wilcoxon_permutation_seed))) {
        stop("wilcoxon_permutation_seed must be NULL or a single numeric value.")
    }
    if (!inherits(recordseq_data, "SummarizedExperiment")) {
        stop("recordseq_data must be a SummarizedExperiment")
    }

    count_matrix <- SummarizedExperiment::assay(recordseq_data, "genomeCounts")
    sample_metadata <- SummarizedExperiment::colData(recordseq_data)

    if (!is.data.frame(sample_metadata)) {
        sample_metadata <- as.data.frame(sample_metadata)
    }

    if (!is.null(compare_by) && !(compare_by %in% colnames(sample_metadata))) {
        stop("compare_by column not found in metadata: ", compare_by)
    }

    if (length(de_methods) == 1 && tolower(de_methods) == "all") {
        de_methods <- c("DESeq2", "edgeR", "wilcoxon")
    }

    for (method in de_methods) {
        if (!(method %in% c("DESeq2", "edgeR", "wilcoxon"))) {
            stop("de_methods must be one or more of: DESeq2, edgeR, wilcoxon, or all")
        }
        if (method == "DESeq2") {
            out.deseq2 <- .deseq(
                count_matrix,
                sample_metadata,
                model_design,
                output = "result",
                use_independent_filtering = use_independent_filtering,
                apply_lfc_shrinkage = shrink_log2_fold_change,
                test = deseq2_test,
                lrt_reduced_model = lrt_reduced_model,
                contrast_by = if (deseq2_test == "Wald") compare_by else NULL
            )
            recordseq_data <- .store_de_results(recordseq_data, "DESeq2",
                out.deseq2)
        } else if (method == "edgeR") {
            out.edger <- .edger(
                count_matrix,
                sample_metadata,
                model_design,
                output = "result",
                coefficient = edger_coefficient
            )
            recordseq_data <- .store_de_results(recordseq_data, "edgeR",
                out.edger)
        } else if (method == "wilcoxon") {
            group <- if (is.null(compare_by)) colnames(sample_metadata)[1] else compare_by
            n_groups <- length(unique(stats::na.omit(sample_metadata[, group])))
            if (n_groups != 2) {
                msg <- paste0(
                    "Wilcoxon test requires exactly two groups in the grouping column (",
                    group,
                    "); found ",
                    n_groups,
                    "."
                )
                if (length(de_methods) == 1) {
                    stop(msg)
                } else {
                    warning(msg, " Skipping wilcoxon.")
                    next
                }
            }
            out.wilcox <- .wilcoxon_test(
                count_matrix,
                sample_metadata,
                group,
                exclude_percentile = wilcoxon_exclude_percentile,
                n_permutations = wilcoxon_n_permutations,
                permutation_seed = wilcoxon_permutation_seed
            )
            recordseq_data <- .store_de_results(recordseq_data, "wilcoxon",
                out.wilcox)
        }
    }

    return(recordseq_data)
}

#' Filter differentially expressed features
#'
#' Filters the results data frame produced by \code{\link{recoRdseq.DE}} by
#' adjusted p-value, absolute log-fold-change threshold, or top-\code{n} rank.
#' For
#' \link[SummarizedExperiment:SummarizedExperiment-class]{SummarizedExperiment}
#' input, the default behavior is to combine
#' DEG sets across all available methods by intersection.
#'
#' @param de_input Either:
#'   \itemize{
#'     \item a \code{data.frame} of DE results (must contain a \code{padj}
#'       or \code{p.adj} column), or
#' \item a
#' \link[SummarizedExperiment:SummarizedExperiment-class]{SummarizedExperiment}
#' returned by
#'       \code{\link{recoRdseq.DE}}.
#'   }
#' When a
#' \link[SummarizedExperiment:SummarizedExperiment-class]{SummarizedExperiment}
#' is provided, results are pulled
#'   automatically from \code{rowData}/\code{metadata}.
#' @param de_methods Character vector of DE methods to use when
#' \code{de_input} is a
#' \link[SummarizedExperiment:SummarizedExperiment-class]{SummarizedExperiment}:
#'   \code{"DESeq2"}, \code{"edgeR"}, \code{"wilcoxon"}, or \code{"all"}.
#'   \code{NULL} (default) uses all methods present in the object.
#'   Ignored when \code{de_input} is a \code{data.frame}.
#' @param combine_methods How to combine DEG sets across methods when
#' \code{de_input} is a
#' \link[SummarizedExperiment:SummarizedExperiment-class]{SummarizedExperiment}
#' and multiple
#'   methods are used: \code{"intersect"} (default) or \code{"union"}.
#' @param max_adjusted_p_value Maximum adjusted p-value threshold (default:
#'   0.05). Ignored when \code{top_n} is provided.
#' @param min_abs_log2_fold_change Minimum absolute log-fold-change threshold
#'   (default: 0). Applied to \code{log2FoldChange} when available (DESeq2 and
#'   Wilcoxon outputs) and \code{logFC} for edgeR outputs. Ignored only when set
#'   to 0.
#' @param top_n Maximum number of top-ranked genes to return (sorted by adjusted
#' p-value). Overrides \code{max_adjusted_p_value} when supplied. Values larger
#' than the number
#'   of available rows are truncated safely.
#' @param de_method Deprecated alias for \code{de_methods}; retained for
#'   backward compatibility.
#' @return A character vector of gene identifiers that pass the specified
#' filter.
#' @examples
#' fake_de <- data.frame(
#'     geneID = c("geneA", "geneB", "geneC"),
#'     padj = c(0.01, 0.2, 0.03)
#' )
#' recoRdseq.filterDEG(fake_de, max_adjusted_p_value = 0.05)
#' @export
recoRdseq.filterDEG <- function(de_input,
                                de_methods = NULL,
                                combine_methods = c("intersect", "union"),
                                max_adjusted_p_value = 0.05,
                                min_abs_log2_fold_change = 0,
                                top_n = NULL,
                                de_method = NULL) {
    combine_methods <- match.arg(combine_methods)

    if (!is.numeric(max_adjusted_p_value) ||
        length(max_adjusted_p_value) != 1 ||
        is.na(max_adjusted_p_value) ||
        max_adjusted_p_value < 0 ||
        max_adjusted_p_value > 1) {
        stop("max_adjusted_p_value must be a single numeric value between 0 and 1")
    }
    if (!is.null(top_n)) {
        if (!is.numeric(top_n) || length(top_n) != 1 || is.na(top_n) || top_n < 1) {
            stop("top_n must be a single positive integer when provided")
        }
        top_n <- as.integer(top_n)
    }
    if (!is.numeric(min_abs_log2_fold_change) ||
        length(min_abs_log2_fold_change) != 1 ||
        is.na(min_abs_log2_fold_change) ||
        min_abs_log2_fold_change < 0) {
        stop("min_abs_log2_fold_change must be a single non-negative numeric value")
    }

    filter_one_result <- function(de_results, method = NULL) {
        padj_col <- if ("padj" %in% colnames(de_results)) {
            "padj"
        } else if ("p.adj" %in% colnames(de_results)) {
            "p.adj"
        } else {
            stop("No adjusted p-value column found (padj or p.adj)")
        }

        gene_col <- if ("geneID" %in% colnames(de_results)) {
            "geneID"
        } else if ("gene" %in% colnames(de_results)) {
            "gene"
        } else {
            NULL
        }

        lfc_candidates <- if (!is.null(method) && identical(method, "edgeR")) {
            c("logFC", "log2FoldChange")
        } else {
            c("log2FoldChange", "logFC")
        }
        lfc_col <- lfc_candidates[lfc_candidates %in% colnames(de_results)]
        if (length(lfc_col) > 0) {
            lfc_col <- lfc_col[1]
        } else {
            lfc_col <- NULL
        }

        get_gene_ids <- function(idx) {
            if (!is.null(gene_col)) {
                as.character(de_results[[gene_col]][idx])
            } else {
                rownames(de_results)[idx]
            }
        }

        pass_lfc <- rep(TRUE, nrow(de_results))
        if (min_abs_log2_fold_change > 0) {
            if (is.null(lfc_col)) {
                stop(
                    "No log-fold-change column found (expected log2FoldChange or logFC) ",
                    "while min_abs_log2_fold_change > 0."
                )
            }
            pass_lfc <- !is.na(de_results[[lfc_col]]) &
                abs(de_results[[lfc_col]]) >= min_abs_log2_fold_change
        }

        if (is.null(top_n)) {
            ord <- which(
                pass_lfc &
                    !is.na(de_results[[padj_col]]) &
                    de_results[[padj_col]] < max_adjusted_p_value
            )
            unique(get_gene_ids(ord))
        } else {
            ord <- order(de_results[[padj_col]], na.last = NA)
            ord <- ord[pass_lfc[ord]]
            if (length(ord) == 0) {
                return(character(0))
            }
            unique(get_gene_ids(ord[seq_len(min(top_n, length(ord)))]))
        }
    }

    normalize_methods <- function(methods) {
        valid_methods <- c("DESeq2", "edgeR", "wilcoxon")
        if (is.null(methods)) {
            return(NULL)
        }
        methods <- unique(as.character(methods))
        if (length(methods) == 1 && tolower(methods) == "all") {
            return(valid_methods)
        }
        canonical <- vapply(methods, function(m) {
            idx <- match(tolower(m), tolower(valid_methods))
            if (is.na(idx)) {
                NA_character_
            } else {
                valid_methods[idx]
            }
        }, character(1))
        if (any(is.na(canonical))) {
            stop("de_methods must be one or more of: DESeq2, edgeR, wilcoxon, or all")
        }
        unique(canonical)
    }

    if (!is.null(de_method)) {
        if (!is.null(de_methods)) {
            stop("Use only one of de_methods or de_method")
        }
        de_methods <- de_method
    }
    de_methods <- normalize_methods(de_methods)

    if (is.data.frame(de_input)) {
        if (!is.null(de_methods)) {
            warning("de_methods/combine_methods are ignored when de_input is a data.frame")
        }
        return(filter_one_result(de_input, method = NULL))
    }
    if (!inherits(de_input, "SummarizedExperiment")) {
        stop("de_input must be either a data.frame or a SummarizedExperiment")
    }

    available_methods <- c("DESeq2", "edgeR", "wilcoxon")
    available_methods <- available_methods[vapply(available_methods,
        function(m) {
        !is.null(.get_de_results(de_input, m))
    }, logical(1))]
    if (length(available_methods) == 0) {
        stop("No DE results found in recordseq_data. Run recoRdseq.DE() first.")
    }

    methods_to_use <- if (is.null(de_methods)) {
        available_methods
    } else {
        missing_methods <- setdiff(de_methods, available_methods)
        if (length(missing_methods) > 0) {
            stop(
                "No DE results found for method(s): ",
                paste(missing_methods, collapse = ", "),
                ". Available methods: ",
                paste(available_methods, collapse = ", "),
                "."
            )
        }
        de_methods
    }

    deg_lists <- lapply(methods_to_use, function(m) {
        filter_one_result(.get_de_results(de_input, m), method = m)
    })
    names(deg_lists) <- methods_to_use

    if (length(deg_lists) == 1) {
        return(deg_lists[[1]])
    }
    if (combine_methods == "union") {
        return(unique(unlist(deg_lists, use.names = FALSE)))
    }

    common <- deg_lists[[1]]
    for (i in 2:length(deg_lists)) {
        if (length(common) == 0) {
            break
        }
        common <- common[common %in% deg_lists[[i]]]
    }
    unique(common)
}

#' Save DEG list to file
#'
#' Writes DEG outputs to CSV or TXT without quotes or numeric row indices.
#'
#' @param deg_list DEG input to save. One of:
#'   \itemize{
#' \item a
#' \link[SummarizedExperiment:SummarizedExperiment-class]{SummarizedExperiment}
#' containing DE results (default:
#'       exports the full DE table for \code{de_method} and adds a DEG flag),
#'     \item a character vector or one-column \code{data.frame} of genes
#'       (typically from \code{\link{recoRdseq.filterDEG}}), exported as a
#'       simple list unless \code{recordseq_data} is also provided.
#'   }
#' @param output_file Output file path.
#' @param file_format Output format: \code{"csv"} (default) or \code{"txt"}.
#' @param recordseq_data Optional
#' \link[SummarizedExperiment:SummarizedExperiment-class]{SummarizedExperiment}
#' with DE
#'   results. When provided with a gene list in \code{deg_list}, exports the
#'   full DE table (from \code{de_method}) plus a DEG flag column marking genes
#'   present in \code{deg_list}.
#' @param de_method DE method used for full-table export:
#'   \code{"DESeq2"} (default), \code{"edgeR"}, or \code{"wilcoxon"}.
#'   If \code{"DESeq2"} results are unavailable, the first available method
#'   in \code{c("edgeR", "wilcoxon")} is used automatically.
#' @param deg_flag_column Column name used to mark DEG membership in full-table
#'   exports (default: \code{"isDEG"}).
#' @return Invisibly returns \code{output_file}.
#' @examples
#' rec <- SummarizedExperiment::SummarizedExperiment(
#'     assays = list(genomeCounts = matrix(
#'         c(10, 12, 9, 13),
#'         nrow = 2,
#'         dimnames = list(c("geneA", "geneB"), c("s1", "s2"))
#'     )),
#'     colData = S4Vectors::DataFrame(
#'         condition = c("control", "treatment"),
#'         row.names = c("s1", "s2")
#'     )
#' )
#' S4Vectors::metadata(rec)$DESeq2_results <- data.frame(
#'     geneID = c("geneA", "geneB"),
#'     padj = c(0.01, 0.2)
#' )
#' out <- tempfile(fileext = ".csv")
#' recoRdseq.saveDEG(rec, out, file_format = "csv")
#' @export
recoRdseq.saveDEG <- function(deg_list,
                              output_file,
                              file_format = c("csv", "txt"),
                              recordseq_data = NULL,
                              de_method = c("DESeq2", "edgeR", "wilcoxon"),
                              deg_flag_column = "isDEG") {
    file_format <- match.arg(file_format)
    de_method <- match.arg(de_method)
    if (missing(output_file) || !is.character(output_file) || length(output_file) != 1) {
        stop("output_file must be a single file path")
    }
    if (!is.character(deg_flag_column) || length(deg_flag_column) != 1 || nchar(deg_flag_column) == 0) {
        stop("deg_flag_column must be a non-empty string")
    }

    extract_gene_list <- function(x) {
        if (is.null(x)) {
            return(character(0))
        }
        genes <- NULL
        if (is.data.frame(x)) {
            if (ncol(x) == 0) {
                genes <- character(0)
            } else {
                genes <- as.character(x[[1]])
            }
        } else {
            genes <- as.character(x)
        }
        genes <- unique(genes[!is.na(genes) & genes != ""])
        genes
    }

    if (inherits(deg_list, "SummarizedExperiment")) {
        if (!is.null(recordseq_data)) {
            stop("Provide a SummarizedExperiment in either deg_list or recordseq_data, not both")
        }
        recordseq_data <- deg_list
        deg_list <- NULL
    }

    if (!is.null(recordseq_data) && !inherits(recordseq_data,
        "SummarizedExperiment")) {
        stop("recordseq_data must be a SummarizedExperiment when provided")
    }

    out_dir <- dirname(output_file)
    if (!dir.exists(out_dir)) {
        dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    }

    if (!is.null(recordseq_data)) {
        selected_method <- de_method
        full_results <- .get_de_results(recordseq_data, selected_method)
        if (is.null(full_results)) {
            if (selected_method == "DESeq2") {
                fallback_methods <- c("edgeR", "wilcoxon")
                available_fallback <- fallback_methods[vapply(fallback_methods,
                    function(m) {
                    !is.null(.get_de_results(recordseq_data, m))
                }, logical(1))]
                if (length(available_fallback) > 0) {
                    selected_method <- available_fallback[1]
                    full_results <- .get_de_results(recordseq_data,
                        selected_method)
                    warning("No DESeq2 results found; using ", selected_method,
                        " results for export.")
                }
            }
            if (is.null(full_results)) {
                stop("No ", de_method,
                    " results found in recordseq_data. Run recoRdseq.DE() first.")
            }
        }
        full_df <- as.data.frame(full_results, stringsAsFactors = FALSE)

        gene_ids <- if ("geneID" %in% colnames(full_df)) {
            as.character(full_df$geneID)
        } else if ("gene" %in% colnames(full_df)) {
            as.character(full_df$gene)
        } else {
            rownames(full_df)
        }
        full_df$geneID <- as.character(gene_ids)

        if (deg_flag_column %in% colnames(full_df)) {
            warning("Column '", deg_flag_column,
                "' already exists and will be overwritten.")
        }

        deg_genes <- if (is.null(deg_list)) {
            recoRdseq.filterDEG(recordseq_data, de_methods = selected_method)
        } else {
            extract_gene_list(deg_list)
        }
        full_df[[deg_flag_column]] <- full_df$geneID %in% deg_genes

        ordered_cols <- c(
            "geneID",
            deg_flag_column,
            setdiff(colnames(full_df), c("geneID", deg_flag_column))
        )
        out_df <- full_df[, ordered_cols, drop = FALSE]

        if (file_format == "csv") {
            utils::write.table(
                out_df,
                file = output_file,
                sep = ",",
                quote = FALSE,
                row.names = FALSE,
                col.names = TRUE
            )
        } else {
            utils::write.table(
                out_df,
                file = output_file,
                sep = "\t",
                quote = FALSE,
                row.names = FALSE,
                col.names = TRUE
            )
        }
        return(invisible(output_file))
    }

    genes <- extract_gene_list(deg_list)
    if (length(genes) == 0 && !is.null(deg_list) && is.data.frame(deg_list) && nrow(deg_list) > 0) {
        warning("No non-empty gene identifiers found in deg_list")
    }

    if (file_format == "csv") {
        out_df <- data.frame(geneID = genes, stringsAsFactors = FALSE)
        utils::write.table(
            out_df,
            file = output_file,
            sep = ",",
            quote = FALSE,
            row.names = FALSE,
            col.names = TRUE
        )
    } else {
        writeLines(genes, con = output_file, sep = "\n", useBytes = TRUE)
    }

    invisible(output_file)
}

#' Save recoRdseq plots to PDF
#'
#' Saves one or more plot objects to PDF files.
#'
#' @param plot_objects A named list of plots (as returned by
#'   \code{\link{recoRdseq.plot}}) or a single plot object.
#' @param output_dir Directory where PDF files will be written.
#' @param filename_prefix Prefix used for output filenames.
#' @param width Plot width in inches.
#' @param height Plot height in inches.
#' @return Invisibly returns a character vector of saved file paths.
#' @examples
#' input_dir <- system.file("extdata", package = "recoRdseq")
#' rec <- recoRdseq.input(input_dir)
#' rec_pp <- recoRdseq.preprocess(rec, min_sample_counts = 1000)
#' group_col <-
#' colnames(as.data.frame(SummarizedExperiment::colData(rec_pp)))[1]
#' p <- recoRdseq.plot(rec_pp, plot_types = c("bar", "pca"), color_by =
#' group_col)
#' recoRdseq.savePlots(p, tempdir(), filename_prefix = "recordseq")
#' @export
recoRdseq.savePlots <- function(plot_objects,
                                output_dir = ".",
                                filename_prefix = "recordseq_plot",
                                width = 7,
                                height = 5) {
    if (!is.character(output_dir) || length(output_dir) != 1) {
        stop("output_dir must be a single directory path")
    }
    if (!dir.exists(output_dir)) {
        dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    }
    if (!is.character(filename_prefix) || length(filename_prefix) != 1 || nchar(filename_prefix) == 0) {
        stop("filename_prefix must be a non-empty string")
    }
    if (!is.numeric(width) || length(width) != 1 || width <= 0) {
        stop("width must be a positive number")
    }
    if (!is.numeric(height) || length(height) != 1 || height <= 0) {
        stop("height must be a positive number")
    }

    if (!is.list(plot_objects)) {
        plot_objects <- list(plot = plot_objects)
    }
    if (length(plot_objects) == 0) {
        stop("plot_objects is empty")
    }
    if (is.null(names(plot_objects))) {
        names(plot_objects) <- paste0("plot", seq_along(plot_objects))
    }
    names(plot_objects)[names(plot_objects) == ""] <- paste0(
        "plot",
        which(names(plot_objects) == "")
    )

    saved_files <- character(length(plot_objects))

    save_one_plot <- function(plot_obj, file_path) {
        if (inherits(plot_obj, "ggplot")) {
            ggplot2::ggsave(
                filename = file_path,
                plot = plot_obj,
                width = width,
                height = height,
                units = "in",
                device = grDevices::pdf
            )
            return(invisible(NULL))
        }

        if (inherits(plot_obj, "pheatmap") && !is.null(plot_obj$gtable)) {
            grDevices::pdf(file = file_path, width = width, height = height)
            on.exit(grDevices::dev.off(), add = TRUE)
            grid::grid.newpage()
            grid::grid.draw(plot_obj$gtable)
            return(invisible(NULL))
        }

        if (inherits(plot_obj, "grob") || inherits(plot_obj, "gtable")) {
            grDevices::pdf(file = file_path, width = width, height = height)
            on.exit(grDevices::dev.off(), add = TRUE)
            grid::grid.newpage()
            grid::grid.draw(plot_obj)
            return(invisible(NULL))
        }

        stop("Unsupported plot object class: ", paste(class(plot_obj),
            collapse = ", "))
    }

    for (i in seq_along(plot_objects)) {
        nm <- gsub("[^[:alnum:]_]+", "_", names(plot_objects)[i])
        file_path <- file.path(output_dir, paste0(filename_prefix, "_", nm,
            ".pdf"))
        save_one_plot(plot_objects[[i]], file_path)
        saved_files[i] <- file_path
    }

    invisible(saved_files)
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
    if (is.data.frame(results)) {
        padj_col <- if ("padj" %in% colnames(results)) {
            "padj"
        } else if ("p.adj" %in% colnames(results)) {
            "p.adj"
        } else {
            NULL
        }
        if (!is.null(padj_col)) {
            oe <- order(results[[padj_col]], na.last = TRUE)
            results <- results[oe, , drop = FALSE]
        }
    }
    stored <- TRUE
    tryCatch(
        {
            SummarizedExperiment::rowData(rec)[[slot_name]] <- results
        },
        error = function(e) {
            stored <- FALSE
        }
    )
    S4Vectors::metadata(rec)[[slot_name]] <- results
    if (!stored) {
        warning("Failed to store ", slot_name,
            " in rowData; stored in metadata instead.")
    }
    rec
}

# Palette + themes for publication-ready plots ---------------------------------

.recordseq_palette <- function(n) {
    # Nature Publishing Group (NPG) palette - the standard for Nature, Science,
    # Cell
    base <- c(
        "#E64B35", # vermillion red
        "#4DBBD5", # sky blue
        "#00A087", # teal
        "#3C5488", # navy
        "#F39B7F", # salmon
        "#8491B4", # lavender slate
        "#91D1C2", # mint
        "#DC0000", # crimson
        "#7E6148", # umber
        "#B09C85" # warm taupe
    )
    if (n <= length(base)) {
        return(base[seq_len(n)])
    }
    grDevices::colorRampPalette(base)(n)
}

# Build a named color vector for every level of group_values.
# Called once, immediately after sample filtering, so every plot in a
# recoRdseq.plot() call shares an identical color scheme.
#
# user_colors: optional named character vector (e.g.
#   c(Control = "#E64B35", Treatment = "#4DBBD5")). Unnamed vectors are
#   matched positionally to group levels in their order of appearance.
#   Any group not covered receives an automatic NPG colour.
.build_group_colors <- function(group_values, user_colors = NULL) {
    lvls <- levels(factor(as.character(group_values),
        levels = unique(as.character(group_values))
    ))
    auto_colors <- stats::setNames(.recordseq_palette(length(lvls)), lvls)

    if (!is.null(user_colors)) {
        if (!is.character(user_colors)) {
            stop(
                "group_color_map must be a named character vector of valid colour codes ",
                "(e.g. c(Control = '#E64B35', Treatment = '#4DBBD5'))"
            )
        }
        # Accept unnamed vectors: assign positionally
        if (is.null(names(user_colors))) {
            names(user_colors) <- lvls[seq_along(user_colors)]
        }
        # Warn about names that don't match any group level
        unknown <- setdiff(names(user_colors), lvls)
        if (length(unknown) > 0L) {
            warning(
                "group_color_map contains name(s) not matching any group level: ",
                paste(unknown, collapse = ", ")
            )
        }
        # Override auto colors only for groups the user specified
        valid <- intersect(names(user_colors), lvls)
        auto_colors[valid] <- user_colors[valid]
    }
    auto_colors
}

.recordseq_theme_scatter <- function(base_size = 11,
    base_family = "Helvetica") {
    ggplot2::theme_classic(base_size = base_size, base_family = base_family) +
        ggplot2::theme(
            panel.grid = ggplot2::element_blank(),
            panel.border = ggplot2::element_rect(fill = NA, color = "#2B2D42",
                linewidth = 0.35),
            axis.line = ggplot2::element_blank(),
            legend.position = "right",
            legend.title = ggplot2::element_blank(),
            legend.key = ggplot2::element_blank(),
            legend.background = ggplot2::element_blank(),
            plot.background = ggplot2::element_rect(fill = "#FBFBF7",
                color = NA),
            panel.background = ggplot2::element_rect(fill = "#FBFBF7",
                color = NA),
            text = ggplot2::element_text(color = "#1A1A1A"),
            axis.text = ggplot2::element_text(color = "#1A1A1A")
        )
}

.recordseq_theme_bar <- function(base_size = 11, base_family = "Helvetica") {
    ggplot2::theme_bw(base_size = base_size, base_family = base_family) +
        ggplot2::theme(
            plot.background = ggplot2::element_rect(fill = "#FFFFFF",
                color = NA),
            panel.background = ggplot2::element_rect(fill = "#FFFFFF",
                color = NA),
            panel.border = ggplot2::element_blank(),
            axis.line.x = ggplot2::element_line(color = "#444444",
                linewidth = 0.45),
            axis.line.y = ggplot2::element_line(color = "#444444",
                linewidth = 0.45),
            panel.grid.major.y = ggplot2::element_line(color = "#EBEBEB",
                linewidth = 0.35),
            panel.grid.major.x = ggplot2::element_blank(),
            panel.grid.minor = ggplot2::element_blank(),
            axis.ticks = ggplot2::element_line(color = "#444444",
                linewidth = 0.3),
            axis.ticks.length = ggplot2::unit(3, "pt"),
            axis.text.x = ggplot2::element_text(
                angle = 0, hjust = 0.5, vjust = 1, color = "#444444",
                    size = ggplot2::rel(0.85)
            ),
            axis.text.y = ggplot2::element_text(color = "#444444",
                size = ggplot2::rel(0.85)),
            axis.title.x = ggplot2::element_text(
                color = "#222222", size = ggplot2::rel(0.9), face = "bold",
                    margin = ggplot2::margin(t = 8)
            ),
            axis.title.y = ggplot2::element_text(
                color = "#222222", size = ggplot2::rel(0.9), face = "bold",
                    margin = ggplot2::margin(r = 8)
            ),
            plot.title = ggplot2::element_text(
                hjust = 0.5, face = "bold", color = "#111111",
                    size = ggplot2::rel(1.15),
                margin = ggplot2::margin(b = 6)
            ),
            plot.subtitle = ggplot2::element_text(
                hjust = 0.5, color = "#666666", size = ggplot2::rel(0.88),
                margin = ggplot2::margin(b = 8)
            ),
            plot.caption = ggplot2::element_text(
                hjust = 1, color = "#888888", size = ggplot2::rel(0.75),
                    face = "italic"
            ),
            legend.position = "top",
            legend.title = ggplot2::element_blank(),
            legend.key = ggplot2::element_blank(),
            legend.background = ggplot2::element_blank(),
            legend.text = ggplot2::element_text(color = "#333333",
                size = ggplot2::rel(0.85)),
            legend.spacing.x = ggplot2::unit(0.35, "cm"),
            plot.margin = ggplot2::margin(12, 16, 10, 10)
        )
}

.recordseq_theme_umap <- function(base_size = 11, base_family = "Helvetica") {
    ggplot2::theme_void(base_size = base_size, base_family = base_family) +
        ggplot2::theme(
            legend.position = "right",
            legend.title = ggplot2::element_blank(),
            legend.key = ggplot2::element_blank(),
            legend.background = ggplot2::element_blank(),
            plot.background = ggplot2::element_rect(fill = "#FBFBF7",
                color = NA),
            panel.background = ggplot2::element_rect(fill = "#FBFBF7",
                color = NA),
            strip.background = ggplot2::element_rect(fill = "#EFEFEA",
                color = NA),
            strip.text = ggplot2::element_text(
                color = "#222222",
                size = ggplot2::rel(0.9),
                face = "bold"
            ),
            plot.margin = ggplot2::margin(12, 16, 10, 10)
        )
}

.recordseq_theme_volcano <- function(base_size = 11,
    base_family = "Helvetica") {
    ggplot2::theme_bw(base_size = base_size, base_family = base_family) +
        ggplot2::theme(
            plot.background = ggplot2::element_rect(fill = "#FFFFFF",
                color = NA),
            panel.background = ggplot2::element_rect(fill = "#FFFFFF",
                color = NA),
            panel.border = ggplot2::element_rect(
                fill = NA, color = "#444444",
                linewidth = 0.4
            ),
            panel.grid.major = ggplot2::element_line(color = "#F0F0F0",
                linewidth = 0.3),
            panel.grid.minor = ggplot2::element_blank(),
            axis.ticks = ggplot2::element_line(color = "#444444",
                linewidth = 0.3),
            axis.ticks.length = ggplot2::unit(3, "pt"),
            axis.text = ggplot2::element_text(
                color = "#444444",
                size = ggplot2::rel(0.85)
            ),
            axis.title = ggplot2::element_text(
                color = "#222222",
                size = ggplot2::rel(0.95),
                face = "bold"
            ),
            plot.title = ggplot2::element_text(
                hjust = 0.5, face = "bold",
                color = "#111111",
                size = ggplot2::rel(1.15),
                margin = ggplot2::margin(b = 6)
            ),
            plot.caption = ggplot2::element_text(
                hjust = 0.5, color = "#888888",
                size = ggplot2::rel(0.75),
                face = "italic"
            ),
            legend.position = "none",
            plot.margin = ggplot2::margin(12, 16, 10, 10)
        )
}

.recordseq_heatmap_palette <- function(n = 101) {
    grDevices::colorRampPalette(c("#1F2A44", "#FBFBF7", "#A63D40"))(n)
}

#' Visualize Record-seq results
#'
#' Generates publication-ready plots for multiple aspects of Record-seq data,
#' including group-level bar charts (mean per group with individual sample
#' points), feature-level boxplots, PCA, UMAP, clustered heatmaps, and
#' volcano plots.
#'
#' @param recordseq_data A
#' \link[SummarizedExperiment:SummarizedExperiment-class]{SummarizedExperiment}
#' containing assays and
#'   sample metadata.
#' @param plot_types Character vector specifying which plot types to generate.
#'   Any combination of \code{"bar"}, \code{"pca"}, \code{"umap"},
#'   \code{"feature_bar"}, \code{"heatmap"}, and \code{"volcano"}.
#' @param data_assay Name of the assay to use for ordination and heatmap
#'   (default: \code{"normCounts"} if present, otherwise \code{"genomeCounts"}).
#' @param color_by Name(s) of \code{colData} columns used for color grouping.
#'   When multiple columns are supplied, bar/PCA/UMAP plots are faceted by the
#'   selected grouping variable. \code{NULL} (default) uses the first metadata
#'   column.
#' @param bar_value Value(s) to plot on the bar chart y-axis. The default is
#'   \code{"genomeCounts"} (library size from the \code{genomeCounts} assay).
#'   Additional values may be metadata column names. Multiple values are plotted
#'   as facets.
#'   Bars show the mean within each \code{color_by} group and points show
#'   individual samples.
#' @param feature_ids Feature IDs (for example, gene IDs) to plot when
#'   \code{plot_types} includes \code{"feature_bar"}. Multiple IDs are faceted.
#' @param feature_data_assay Assay used for feature-level boxplots
#'   (default: \code{"normCounts"} if present, otherwise \code{"genomeCounts"}).
#' @param volcano_de_method DE method whose results are used for the volcano
#' plot;
#'   must match a key in \code{S4Vectors::metadata(recordseq_data)} (default:
#'   \code{"DESeq2"}).
#' @param top_variable_features Number of most variable features to use for
#' PCA, UMAP,
#'   and heatmaps when \code{heatmap_feature_source = "top_variable"}
#'   (default: 500).
#' @param heatmap_feature_source Feature source for heatmaps:
#'   \code{"top_variable"} (default), \code{"deg"}, or \code{"custom"}.
#' @param heatmap_custom_features Custom feature IDs used when
#'   \code{heatmap_feature_source = "custom"}.
#' @param heatmap_de_methods DE methods used to define heatmap features when
#'   \code{heatmap_feature_source = "deg"}. Passed to
#'   \code{\link{recoRdseq.filterDEG}}.
#' @param heatmap_combine_methods DEG set combiner for heatmap DEG selection:
#'   \code{"intersect"} (default) or \code{"union"}.
#' @param heatmap_max_adjusted_p_value Adjusted p-value threshold passed to
#'   \code{\link{recoRdseq.filterDEG}} when
#'   \code{heatmap_feature_source = "deg"} (default: 0.05).
#' @param heatmap_top_n Optional top-\code{n} argument passed to
#'   \code{\link{recoRdseq.filterDEG}} when
#'   \code{heatmap_feature_source = "deg"}.
#' @param heatmap_n_features Optional maximum number of heatmap features to
#'   display after feature selection (default: \code{NULL}, no additional cap).
#' @param max_adjusted_p_value Adjusted p-value threshold for the volcano plot
#'   (default: 0.1). Dotted horizontal line and coloring cutoff.
#' @param min_abs_log2_fold_change Absolute log\eqn{_2} fold-change threshold
#' for the
#'   volcano plot (default: 0.5). Dotted vertical lines are drawn at
#'   \code{+/-min_abs_log2_fold_change}.
#' @param volcano_top_labels_per_direction Number of top genes to label per
#' direction (up and
#'   down) in the volcano plot, ranked by
#'   \eqn{-\log_{10}(\mathrm{padj}) \times |\mathrm{lfc}|} (default: 5).
#' @param group_color_map Optional named character vector of hex colour codes
#' that
#'   maps group labels to colours, e.g.
#'   \code{c(Control = "#E64B35", Treatment = "#4DBBD5")}. Names must match
#'   the values in the \code{color_by} grouping. With multiple \code{color_by}
#'   columns, automatic colours are used.
#' @return A named list of plot objects (\code{ggplot2} or \code{pheatmap}).
#' @examples
#' input_dir <- system.file("extdata", package = "recoRdseq")
#' rec <- recoRdseq.input(input_dir)
#' rec_pp <- recoRdseq.preprocess(rec, min_sample_counts = 1000)
#' group_col <-
#' colnames(as.data.frame(SummarizedExperiment::colData(rec_pp)))[1]
#' plots <- recoRdseq.plot(rec_pp, plot_types = c("bar", "pca"), color_by =
#' group_col)
#' plots$bar
#' plots$pca
#' @export
recoRdseq.plot <- function(recordseq_data,
                           plot_types = c("bar", "pca", "umap", "heatmap",
                               "volcano"),
                           data_assay = NULL,
                           color_by = NULL,
                           bar_value = "genomeCounts",
                           feature_ids = NULL,
                           feature_data_assay = NULL,
                           volcano_de_method = "DESeq2",
                           top_variable_features = 500,
                           heatmap_feature_source = c("top_variable", "deg",
                               "custom"),
                           heatmap_custom_features = NULL,
                           heatmap_de_methods = NULL,
                           heatmap_combine_methods = c("intersect", "union"),
                           heatmap_max_adjusted_p_value = 0.05,
                           heatmap_top_n = NULL,
                           heatmap_n_features = NULL,
                           max_adjusted_p_value = 0.1,
                           min_abs_log2_fold_change = 0.5,
                           volcano_top_labels_per_direction = 5L,
                           group_color_map = NULL) {
    heatmap_feature_source <- match.arg(heatmap_feature_source)
    heatmap_combine_methods <- match.arg(heatmap_combine_methods)
    if (!inherits(recordseq_data, "SummarizedExperiment")) {
        stop("recordseq_data must be a SummarizedExperiment")
    }
    assay_names <- SummarizedExperiment::assayNames(recordseq_data)
    if (is.null(data_assay)) {
        data_assay <- if ("normCounts" %in% assay_names) {
            "normCounts"
        } else {
            "genomeCounts"
        }
    }
    if (!is.character(data_assay) ||
        length(data_assay) != 1 ||
        is.na(data_assay) ||
        data_assay == "") {
        stop("data_assay must be a single non-empty assay name")
    }
    if (is.null(feature_data_assay)) {
        feature_data_assay <- if ("normCounts" %in% assay_names) {
            "normCounts"
        } else {
            "genomeCounts"
        }
    }
    if (!is.character(feature_data_assay) ||
        length(feature_data_assay) != 1 ||
        is.na(feature_data_assay) ||
        feature_data_assay == "") {
        stop("feature_data_assay must be a single non-empty assay name")
    }
    if (!(data_assay %in% assay_names)) {
        stop("data_assay not found in recordseq_data assays: ", data_assay)
    }
    if (!(feature_data_assay %in% assay_names)) {
        stop("feature_data_assay not found in recordseq_data assays: ",
            feature_data_assay)
    }

    data <- SummarizedExperiment::assay(recordseq_data, data_assay)
    data <- .coerce_numeric_matrix(data, context = data_assay)
    sample_metadata <- as.data.frame(SummarizedExperiment::colData(recordseq_data))

    if (!identical(rownames(sample_metadata), colnames(data))) {
        common <- intersect(rownames(sample_metadata), colnames(data))
        if (length(common) == 0) {
            stop("No overlapping sample names between data and metadata")
        }
        data <- data[, common, drop = FALSE]
        sample_metadata <- sample_metadata[common, , drop = FALSE]
    }

    if (!is.null(top_variable_features)) {
        if (!is.numeric(top_variable_features) ||
            length(top_variable_features) != 1 ||
            is.na(top_variable_features) ||
            top_variable_features < 1) {
            stop("top_variable_features must be a single positive integer when provided")
        }
        top_variable_features <- as.integer(top_variable_features)
    }
    if (!is.numeric(max_adjusted_p_value) ||
        length(max_adjusted_p_value) != 1 ||
        is.na(max_adjusted_p_value) ||
        max_adjusted_p_value < 0 ||
        max_adjusted_p_value > 1) {
        stop("max_adjusted_p_value must be a single numeric value between 0 and 1")
    }
    if (!is.numeric(heatmap_max_adjusted_p_value) ||
        length(heatmap_max_adjusted_p_value) != 1 ||
        is.na(heatmap_max_adjusted_p_value) ||
        heatmap_max_adjusted_p_value < 0 ||
        heatmap_max_adjusted_p_value > 1) {
        stop("heatmap_max_adjusted_p_value must be a single numeric value between 0 and 1")
    }
    if (!is.null(heatmap_top_n)) {
        if (!is.numeric(heatmap_top_n) ||
            length(heatmap_top_n) != 1 ||
            is.na(heatmap_top_n) ||
            heatmap_top_n < 1) {
            stop("heatmap_top_n must be a single positive integer when provided")
        }
        heatmap_top_n <- as.integer(heatmap_top_n)
    }
    if (!is.null(heatmap_n_features)) {
        if (!is.numeric(heatmap_n_features) ||
            length(heatmap_n_features) != 1 ||
            is.na(heatmap_n_features) ||
            heatmap_n_features < 1) {
            stop("heatmap_n_features must be a single positive integer when provided")
        }
        heatmap_n_features <- as.integer(heatmap_n_features)
    }
    if (!is.numeric(min_abs_log2_fold_change) ||
        length(min_abs_log2_fold_change) != 1 ||
        is.na(min_abs_log2_fold_change) ||
        min_abs_log2_fold_change < 0) {
        stop("min_abs_log2_fold_change must be a single non-negative numeric value")
    }
    if (!is.numeric(volcano_top_labels_per_direction) ||
        length(volcano_top_labels_per_direction) != 1 ||
        is.na(volcano_top_labels_per_direction) ||
        volcano_top_labels_per_direction < 0) {
        stop("volcano_top_labels_per_direction must be a single non-negative integer")
    }
    volcano_top_labels_per_direction <- as.integer(volcano_top_labels_per_direction)

    if (is.null(color_by)) {
        color_columns <- if (ncol(sample_metadata) > 0) colnames(sample_metadata)[1] else character(0)
    } else if (ncol(sample_metadata) > 0) {
        if (!is.character(color_by)) {
            stop("color_by must be NULL or a character vector of metadata columns")
        }
        color_columns <- unique(color_by)
    } else {
        color_columns <- character(0)
    }

    if (length(color_columns) == 0) {
        sample_metadata$recordseq_group <- "group"
        color_columns <- "recordseq_group"
    }

    missing_color_columns <- setdiff(color_columns, colnames(sample_metadata))
    if (length(missing_color_columns) > 0) {
        stop(
            "color_by column(s) not found in metadata: ",
            paste(missing_color_columns, collapse = ", ")
        )
    }
    if (length(color_columns) > 1 && !is.null(group_color_map)) {
        warning("group_color_map is applied only when one color_by column is provided")
    }

    sample_levels <- colnames(data)
    color_groups <- do.call(rbind, lapply(color_columns, function(col) {
        vals <- as.character(sample_metadata[[col]])
        vals[is.na(vals) | vals == ""] <- "NA"
        data.frame(
            sample = rownames(sample_metadata),
            facet = col,
            group = vals,
            stringsAsFactors = FALSE
        )
    }))
    color_groups$sample <- as.character(color_groups$sample)
    color_groups$facet <- factor(color_groups$facet, levels = color_columns)
    group_levels <- unique(color_groups$group)
    group_colors <- .build_group_colors(
        factor(color_groups$group, levels = group_levels),
        user_colors = if (length(color_columns) == 1) group_color_map else NULL
    )

    expand_by_color <- function(df, sample_col = "sample") {
        out_df <- merge(
            df,
            color_groups,
            by.x = sample_col,
            by.y = "sample",
            all.x = TRUE,
            sort = FALSE
        )
        out_df[[sample_col]] <- factor(out_df[[sample_col]],
            levels = sample_levels)
        out_df$facet <- factor(out_df$facet, levels = color_columns)
        out_df$group <- factor(out_df$group, levels = names(group_colors))
        out_df
    }

    set_grob_linewidth <- function(grob, line_width) {
        if (is.null(grob)) {
            return(grob)
        }
        if (!is.null(grob$gp)) {
            grob$gp$lwd <- line_width
        }
        if (!is.null(grob$children) && length(grob$children) > 0) {
            child_names <- names(grob$children)
            if (length(child_names) > 0) {
                for (nm in child_names) {
                    grob$children[[nm]] <- set_grob_linewidth(grob$children[[nm]], line_width)
                }
            } else {
                for (i in seq_along(grob$children)) {
                    grob$children[[i]] <- set_grob_linewidth(grob$children[[i]],
                        line_width)
                }
            }
        }
        if (!is.null(grob$grobs) && length(grob$grobs) > 0) {
            for (i in seq_along(grob$grobs)) {
                grob$grobs[[i]] <- set_grob_linewidth(grob$grobs[[i]],
                    line_width)
            }
        }
        grob
    }

    plot_types <- tolower(plot_types)
    out <- list()

    if ("bar" %in% plot_types) {
        if (!is.character(bar_value)) {
            stop("bar_value must be a character vector")
        }
        bar_metrics <- unique(as.character(bar_value))
        if (length(bar_metrics) == 0 || any(is.na(bar_metrics)) || any(bar_metrics == "")) {
            stop("bar_value must contain at least one non-empty value")
        }

        raw_counts <- SummarizedExperiment::assay(recordseq_data,
            "genomeCounts")
        raw_counts <- raw_counts[, colnames(data), drop = FALSE]

        bar_parts <- lapply(bar_metrics, function(metric) {
            if (metric == "genomeCounts") {
                y <- colSums(raw_counts)
                y_label <- "genomeCounts"
            } else if (metric %in% colnames(sample_metadata)) {
                y <- sample_metadata[[metric]]
                y_label <- metric
            } else {
                stop("bar_value not found in metadata and not 'genomeCounts': ",
                    metric)
            }

            if (is.factor(y)) {
                y <- as.character(y)
            }
            if (is.character(y)) {
                y_trim <- trimws(y)
                y_missing <- is.na(y_trim)
                y_numeric_like <- grepl(
                    "^[+-]?(?:\\d+\\.?\\d*|\\.\\d+)(?:[eE][+-]?\\d+)?$",
                    y_trim
                )
                y_numeric_like[y_missing] <- FALSE
                if (any(!y_missing & !y_numeric_like)) {
                    stop("bar_value column must be numeric: ", metric)
                }
            }

            y_num <- as.numeric(y)
            if (any(is.na(y_num) & !is.na(y))) {
                stop("bar_value column must be numeric: ", metric)
            }

            data.frame(
                sample = colnames(data),
                value = y_num,
                metric = metric,
                metric_label = y_label,
                stringsAsFactors = FALSE
            )
        })
        bar_df <- do.call(rbind, bar_parts)
        bar_df$metric <- factor(bar_df$metric, levels = bar_metrics)
        bar_df <- expand_by_color(bar_df)
        x_label <- if (length(color_columns) == 1) color_columns[1] else "Group"
        y_label <- if (length(bar_metrics) == 1) {
            unique(as.character(bar_df$metric_label))[1]
        } else {
            "Value"
        }

        p_bar <- ggplot2::ggplot(bar_df, ggplot2::aes(x = group, y = value,
            fill = group)) +
            ggplot2::stat_summary(fun = mean, geom = "bar", width = 0.72,
                color = NA) +
            ggplot2::stat_summary(
                fun.data = ggplot2::mean_se,
                geom = "errorbar",
                width = 0.18,
                linewidth = 0.3,
                color = "#1A1A1A"
            ) +
            ggplot2::geom_point(
                position = ggplot2::position_jitter(width = 0.14, height = 0),
                shape = 21,
                size = 2.1,
                stroke = 0.25,
                color = "#1A1A1A",
                alpha = 0.9,
                show.legend = FALSE
            ) +
            ggplot2::scale_fill_manual(values = group_colors, drop = FALSE) +
            ggplot2::labs(x = x_label, y = y_label) +
            .recordseq_theme_bar()
        if (length(bar_metrics) > 1 && length(color_columns) > 1) {
            p_bar <- p_bar + ggplot2::facet_grid(metric ~ facet,
                scales = "free_y")
        } else if (length(bar_metrics) > 1) {
            p_bar <- p_bar + ggplot2::facet_wrap(~metric, scales = "free_y")
        } else if (length(color_columns) > 1) {
            p_bar <- p_bar + ggplot2::facet_wrap(~facet)
        }
        out$bar <- p_bar
    }

    if ("feature_bar" %in% plot_types) {
        if (is.null(feature_ids) || length(feature_ids) == 0) {
            stop("feature_ids must be provided when plot_types includes 'feature_bar'")
        }
        feature_ids <- unique(as.character(feature_ids))
        feature_ids <- feature_ids[!is.na(feature_ids) & nzchar(feature_ids)]
        if (length(feature_ids) == 0) {
            stop("feature_ids must include at least one non-empty feature ID")
        }

        feature_data <- SummarizedExperiment::assay(recordseq_data,
            feature_data_assay)
        feature_data <- .coerce_numeric_matrix(feature_data,
            context = feature_data_assay)
        if (!identical(colnames(feature_data), rownames(sample_metadata))) {
            common <- intersect(colnames(feature_data),
                rownames(sample_metadata))
            if (length(common) == 0) {
                stop("No overlapping sample names between feature_data_assay and metadata")
            }
            feature_data <- feature_data[, common, drop = FALSE]
        }

        missing_features <- setdiff(feature_ids, rownames(feature_data))
        if (length(missing_features) > 0) {
            warning(
                length(missing_features), " requested feature(s) not found in ",
                feature_data_assay, "; ignoring."
            )
        }
        feature_ids <- feature_ids[feature_ids %in% rownames(feature_data)]
        if (length(feature_ids) == 0) {
            stop("No requested feature_ids found in assay: ",
                feature_data_assay)
        }

        feature_parts <- lapply(feature_ids, function(fid) {
            data.frame(
                sample = colnames(feature_data),
                value = as.numeric(feature_data[fid, ]),
                feature = fid,
                stringsAsFactors = FALSE
            )
        })
        feature_df <- do.call(rbind, feature_parts)
        feature_df$feature <- factor(feature_df$feature, levels = feature_ids)
        feature_df <- expand_by_color(feature_df)

        x_label <- if (length(color_columns) == 1) color_columns[1] else "Group"
        p_feature <- ggplot2::ggplot(feature_df, ggplot2::aes(x = group,
            y = value, fill = group)) +
            ggplot2::geom_boxplot(
                width = 0.68,
                outlier.shape = NA,
                linewidth = 0.3,
                color = "#1A1A1A",
                alpha = 0.9
            ) +
            ggplot2::geom_point(
                position = ggplot2::position_jitter(width = 0.14, height = 0),
                shape = 21,
                size = 2.1,
                stroke = 0.25,
                color = "#1A1A1A",
                alpha = 0.9,
                show.legend = FALSE
            ) +
            ggplot2::scale_fill_manual(values = group_colors, drop = FALSE) +
            ggplot2::labs(x = x_label, y = feature_data_assay) +
            .recordseq_theme_bar() +
            ggplot2::theme(legend.position = "bottom")

        if (length(feature_ids) > 1 && length(color_columns) > 1) {
            p_feature <- p_feature + ggplot2::facet_grid(feature ~ facet,
                scales = "free_y")
        } else if (length(feature_ids) > 1) {
            p_feature <- p_feature + ggplot2::facet_wrap(~feature,
                scales = "free_y")
        } else if (length(color_columns) > 1) {
            p_feature <- p_feature + ggplot2::facet_wrap(~facet)
        }
        out$feature_bar <- p_feature
    }

    if ("pca" %in% plot_types) {
        pca_input <- data
        if (!is.null(top_variable_features) && nrow(pca_input) > top_variable_features) {
            vars <- matrixStats::rowVars(pca_input)
            top_idx <- order(vars,
                decreasing = TRUE)[seq_len(top_variable_features)]
            pca_input <- pca_input[top_idx, , drop = FALSE]
        }
        pca <- stats::prcomp(t(pca_input), center = TRUE, scale. = TRUE)
        var_expl <- (pca$sdev^2) / sum(pca$sdev^2)
        df <- data.frame(
            PC1 = pca$x[, 1],
            PC2 = pca$x[, 2],
            sample = colnames(data),
            stringsAsFactors = FALSE
        )
        df <- expand_by_color(df)
        p_pca <- ggplot2::ggplot(df, ggplot2::aes(x = PC1, y = PC2)) +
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
        if (length(color_columns) > 1) {
            p_pca <- p_pca + ggplot2::facet_wrap(~facet)
        }
        out$pca <- p_pca
    }

    if ("umap" %in% plot_types) {
        if (!requireNamespace("umap", quietly = TRUE)) {
            warning("UMAP plot requested but umap package is not installed")
        } else {
            umap_input <- data
            if (!is.null(top_variable_features) && nrow(umap_input) > top_variable_features) {
                vars <- matrixStats::rowVars(umap_input)
                top_idx <- order(vars,
                    decreasing = TRUE)[seq_len(top_variable_features)]
                umap_input <- umap_input[top_idx, , drop = FALSE]
            }
            n_umap_samples <- ncol(umap_input)
            if (n_umap_samples < 3) {
                warning("UMAP plot requires at least 3 samples; skipping UMAP.")
            } else {
                umap_cfg <- umap::umap.defaults
                max_neighbors <- n_umap_samples - 1L
                if (is.null(umap_cfg$n_neighbors) || !is.numeric(umap_cfg$n_neighbors)) {
                    umap_cfg$n_neighbors <- min(15L, max_neighbors)
                } else {
                    umap_cfg$n_neighbors <- max(
                        2L,
                        min(as.integer(umap_cfg$n_neighbors), max_neighbors)
                    )
                }

                umap_cfg$random_state <- 1L
                umap_res <- umap::umap(t(umap_input), config = umap_cfg)
                df <- data.frame(
                    UMAP1 = umap_res$layout[, 1],
                    UMAP2 = umap_res$layout[, 2],
                    sample = colnames(data),
                    stringsAsFactors = FALSE
                )
                df <- expand_by_color(df)
                x_range <- range(df$UMAP1, na.rm = TRUE)
                y_range <- range(df$UMAP2, na.rm = TRUE)
                x_span <- diff(x_range)
                y_span <- diff(y_range)
                if (!is.finite(x_span) || x_span == 0) {
                    x_span <- 1
                }
                if (!is.finite(y_span) || y_span == 0) {
                    y_span <- 1
                }
                # Place axis arrows at the bottom-left corner, strictly
                # below/left of all points.
                origin_x <- x_range[1] - 0.08 * x_span
                origin_y <- y_range[1] - 0.08 * y_span
                arrow_x_end <- origin_x + 0.2 * x_span
                arrow_y_end <- origin_y + 0.2 * y_span
                x_upper <- x_range[2] + 0.04 * x_span
                y_upper <- y_range[2] + 0.04 * y_span
                p_umap <- ggplot2::ggplot(df, ggplot2::aes(x = UMAP1,
                    y = UMAP2)) +
                    ggplot2::geom_point(
                        ggplot2::aes(fill = group),
                        shape = 21,
                        size = 3,
                        stroke = 0.35,
                        color = "#2B2D42",
                        alpha = 0.95
                    ) +
                    ggplot2::scale_fill_manual(values = group_colors,
                        drop = FALSE) +
                    ggplot2::annotate(
                        "segment",
                        x = origin_x, xend = arrow_x_end, y = origin_y,
                            yend = origin_y,
                        linewidth = 0.4,
                        color = "#333333",
                        arrow = grid::arrow(length = grid::unit(0.16, "cm"),
                            type = "closed")
                    ) +
                    ggplot2::annotate(
                        "segment",
                        x = origin_x, xend = origin_x, y = origin_y,
                            yend = arrow_y_end,
                        linewidth = 0.4,
                        color = "#333333",
                        arrow = grid::arrow(length = grid::unit(0.16, "cm"),
                            type = "closed")
                    ) +
                    ggplot2::annotate(
                        "text",
                        x = (origin_x + arrow_x_end) / 2,
                        y = origin_y - 0.03 * y_span,
                        label = "UMAP1",
                        size = 3.2,
                        color = "#333333"
                    ) +
                    ggplot2::annotate(
                        "text",
                        x = origin_x - 0.04 * x_span,
                        y = (origin_y + arrow_y_end) / 2,
                        label = "UMAP2",
                        angle = 90,
                        size = 3.2,
                        color = "#333333"
                    ) +
                    ggplot2::scale_x_continuous(
                        limits = c(origin_x - 0.08 * x_span, x_upper),
                        expand = ggplot2::expansion(mult = 0)
                    ) +
                    ggplot2::scale_y_continuous(
                        limits = c(origin_y - 0.08 * y_span, y_upper),
                        expand = ggplot2::expansion(mult = 0)
                    ) +
                    ggplot2::coord_cartesian(clip = "off") +
                    .recordseq_theme_umap()
                if (length(color_columns) > 1) {
                    p_umap <- p_umap + ggplot2::facet_wrap(~facet)
                }
                out$umap <- p_umap
            }
        }
    }

    if ("heatmap" %in% plot_types) {
        heat_features <- rownames(data)
        if (heatmap_feature_source == "top_variable") {
            if (!is.null(top_variable_features) && nrow(data) > top_variable_features) {
                vars <- matrixStats::rowVars(data)
                top_idx <- order(vars,
                    decreasing = TRUE)[seq_len(top_variable_features)]
                heat_features <- rownames(data)[top_idx]
            }
        } else if (heatmap_feature_source == "deg") {
            heat_features <- recoRdseq.filterDEG(
                recordseq_data,
                de_methods = heatmap_de_methods,
                combine_methods = heatmap_combine_methods,
                max_adjusted_p_value = heatmap_max_adjusted_p_value,
                top_n = heatmap_top_n
            )
        } else {
            if (is.null(heatmap_custom_features) || length(heatmap_custom_features) == 0) {
                stop("heatmap_custom_features must be provided when heatmap_feature_source = 'custom'")
            }
            heat_features <- unique(as.character(heatmap_custom_features))
            missing_custom <- setdiff(heat_features, rownames(data))
            if (length(missing_custom) > 0) {
                warning(length(missing_custom),
                    " custom heatmap feature(s) not found in data; ignoring.")
            }
        }

        heat_features <- unique(as.character(heat_features))
        heat_features <- heat_features[heat_features %in% rownames(data)]
        if (!is.null(heatmap_n_features) && length(heat_features) > heatmap_n_features) {
            heat_features <- heat_features[seq_len(heatmap_n_features)]
        }
        if (length(heat_features) == 0) {
            warning("No features available for heatmap after applying heatmap_feature_source")
        } else {
            heat_input <- data[heat_features, , drop = FALSE]

            annotation <- sample_metadata[, color_columns, drop = FALSE]
            rownames(annotation) <- rownames(sample_metadata)
            for (col in color_columns) {
                vals <- as.character(annotation[[col]])
                vals[is.na(vals) | vals == ""] <- "NA"
                annotation[[col]] <- factor(vals, levels = unique(vals))
            }

            annotation_colors <- stats::setNames(vector("list",
                length(color_columns)), color_columns)
            for (col in color_columns) {
                annotation_colors[[col]] <- .build_group_colors(
                    annotation[[col]],
                    user_colors = if (length(color_columns) == 1) group_color_map else NULL
                )
            }

            ph <- pheatmap::pheatmap(
                heat_input,
                scale = "row",
                annotation_col = annotation,
                annotation_colors = annotation_colors,
                color = .recordseq_heatmap_palette(101),
                show_colnames = FALSE,
                treeheight_row = 8,
                cluster_rows = nrow(heat_input) > 1,
                cluster_cols = ncol(heat_input) > 1,
                silent = TRUE
            )

            ph <- tryCatch(
                {
                    if (!is.null(ph$gtable) && !is.null(ph$gtable$layout$name)) {
                        row_idx <- which(ph$gtable$layout$name == "row_tree")
                        col_idx <- which(ph$gtable$layout$name == "col_tree")
                        if (length(row_idx) > 0) {
                            for (i in row_idx) {
                                ph$gtable$grobs[[i]] <- set_grob_linewidth(ph$gtable$grobs[[i]], 0.2)
                            }
                        }
                        if (length(col_idx) > 0) {
                            for (i in col_idx) {
                                ph$gtable$grobs[[i]] <- set_grob_linewidth(ph$gtable$grobs[[i]], 0.3)
                            }
                        }
                    }
                    ph
                },
                error = function(e) ph
            )

            out$heatmap <- ph
        }
    }

    if ("volcano" %in% plot_types) {
        res <- .get_de_results(recordseq_data, volcano_de_method)
        if (is.null(res)) {
            warning("No DE results found for method: ", volcano_de_method)
        } else {
            res_df <- as.data.frame(res)
            lfc_candidates <- grep("^log2FoldChange\\.", colnames(res_df),
                value = TRUE)
            if (length(lfc_candidates) == 0L && "log2FoldChange" %in% colnames(res_df)) {
                lfc_candidates <- "log2FoldChange"
            }
            if (length(lfc_candidates) == 0L) {
                stop("No log2FoldChange column found in DE results")
            }

            select_p_col <- function(columns, suffix) {
                if (nzchar(suffix)) {
                    candidates <- c(
                        paste0("padj.", suffix),
                        paste0("p.adj.", suffix),
                        paste0("pvalue.", suffix),
                        paste0("p.value.", suffix)
                    )
                } else {
                    candidates <- character(0)
                }
                candidates <- c(candidates, "padj", "p.adj", "pvalue",
                    "p.value")
                matched <- candidates[candidates %in% columns]
                if (length(matched) == 0) {
                    NA_character_
                } else {
                    matched[1]
                }
            }

            gene_ids <- if ("geneID" %in% colnames(res_df)) {
                as.character(res_df$geneID)
            } else {
                rownames(res_df)
            }

            volcano_parts <- list()
            for (lfc_col in lfc_candidates) {
                suffix <- if (lfc_col == "log2FoldChange") "" else sub("^log2FoldChange\\.", "", lfc_col)
                p_col <- select_p_col(colnames(res_df), suffix)
                if (is.na(p_col)) {
                    next
                }
                comparison_name <- if (nzchar(suffix)) suffix else "comparison_1"
                volcano_parts[[length(volcano_parts) + 1]] <- data.frame(
                    gene = gene_ids,
                    log2FoldChange = res_df[[lfc_col]],
                    padj = res_df[[p_col]],
                    comparison = comparison_name,
                    stringsAsFactors = FALSE
                )
            }
            if (length(volcano_parts) == 0) {
                stop("No p-value columns found for volcano plot comparisons")
            }

            df_v <- do.call(rbind, volcano_parts)
            df_v$padj[is.na(df_v$padj)] <- 1
            df_v$padj[df_v$padj == 0] <- .Machine$double.xmin
            df_v <- df_v[is.finite(df_v$log2FoldChange) & is.finite(df_v$padj),
                , drop = FALSE]
            df_v$comparison <- factor(df_v$comparison,
                levels = unique(df_v$comparison))
            df_v$neglog10padj <- -log10(df_v$padj)

            df_v$direction <- ifelse(
                df_v$padj < max_adjusted_p_value &
                    df_v$log2FoldChange > min_abs_log2_fold_change,
                "up",
                ifelse(
                    df_v$padj < max_adjusted_p_value &
                        df_v$log2FoldChange < -min_abs_log2_fold_change,
                    "down",
                    "ns"
                )
            )

            resolve_group_color <- function(label, color_map, fallback) {
                if (is.null(label) || is.na(label) || !nzchar(label) || length(color_map) == 0) {
                    return(fallback)
                }
                if (label %in% names(color_map)) {
                    return(unname(color_map[[label]]))
                }

                norm <- function(x) tolower(gsub("[^[:alnum:]]+", "", x))
                target <- norm(label)
                map_names <- names(color_map)
                idx <- which(norm(map_names) == target)
                if (length(idx) > 0) {
                    return(unname(color_map[[map_names[idx[1]]]]))
                }

                fallback
            }

            map_comparison_colors <- function(comparison_levels, color_map) {
                defaults <- .recordseq_palette(2)
                default_down <- defaults[1]
                default_up <- defaults[2]
                if (length(color_map) >= 1) {
                    default_down <- unname(color_map[[1]])
                }
                if (length(color_map) >= 2) {
                    default_up <- unname(color_map[[2]])
                }

                if (length(color_map) >= 2) {
                    fallback_den <- names(color_map)[1]
                    fallback_num <- names(color_map)[2]
                } else {
                    fallback_den <- NA_character_
                    fallback_num <- NA_character_
                }

                out <- lapply(comparison_levels, function(comp) {
                    numerator <- fallback_num
                    denominator <- fallback_den
                    if (grepl("_vs_", comp, fixed = TRUE)) {
                        parts <- strsplit(comp, "_vs_", fixed = TRUE)[[1]]
                        if (length(parts) >= 2) {
                            numerator <- parts[1]
                            denominator <- parts[2]
                        }
                    } else if (grepl("\\.vs\\.", comp)) {
                        parts <- strsplit(comp, "\\.vs\\.")[[1]]
                        if (length(parts) >= 2) {
                            numerator <- parts[1]
                            denominator <- parts[2]
                        }
                    }
                    data.frame(
                        comparison = comp,
                        up_color = resolve_group_color(numerator, color_map,
                            default_up),
                        down_color = resolve_group_color(denominator, color_map,
                            default_down),
                        stringsAsFactors = FALSE
                    )
                })
                do.call(rbind, out)
            }

            rank_top_genes <- function(d, n) {
                if (nrow(d) == 0L || n < 1L) {
                    return(d[0, , drop = FALSE])
                }
                sc <- d$neglog10padj * abs(d$log2FoldChange)
                d[order(sc, decreasing = TRUE)[seq_len(min(n, nrow(d)))], ,
                    drop = FALSE]
            }

            label_parts <- lapply(levels(df_v$comparison), function(comp) {
                d <- df_v[df_v$comparison == comp, , drop = FALSE]
                rbind(
                    rank_top_genes(d[d$direction == "up", , drop = FALSE],
                        volcano_top_labels_per_direction),
                    rank_top_genes(d[d$direction == "down", , drop = FALSE],
                        volcano_top_labels_per_direction)
                )
            })
            label_df <- do.call(rbind, label_parts)
            if (is.null(label_df)) {
                label_df <- df_v[0, , drop = FALSE]
            }

            x_lim <- ceiling(max(abs(df_v$log2FoldChange), na.rm = TRUE) * 1.05)
            if (!is.finite(x_lim) || x_lim < 1) {
                x_lim <- 1
            }

            comparison_levels <- levels(df_v$comparison)
            comparison_color_df <- map_comparison_colors(comparison_levels,
                group_colors)
            comparison_color_df$comparison <- factor(
                comparison_color_df$comparison,
                levels = comparison_levels
            )
            df_v <- merge(
                df_v,
                comparison_color_df,
                by = "comparison",
                all.x = TRUE,
                sort = FALSE
            )
            df_v$comparison <- factor(df_v$comparison,
                levels = comparison_levels)
            df_v$point_color <- ifelse(
                df_v$direction == "up",
                df_v$up_color,
                ifelse(df_v$direction == "down", df_v$down_color, "#CCCCCC")
            )

            summary_df <- data.frame(
                comparison = comparison_levels,
                n_up = integer(length(comparison_levels)),
                n_down = integer(length(comparison_levels)),
                y_max = numeric(length(comparison_levels)),
                stringsAsFactors = FALSE
            )
            for (i in seq_along(comparison_levels)) {
                comp <- comparison_levels[i]
                d <- df_v[df_v$comparison == comp, , drop = FALSE]
                summary_df$n_up[i] <- sum(d$direction == "up")
                summary_df$n_down[i] <- sum(d$direction == "down")
                y_tmp <- max(d$neglog10padj, na.rm = TRUE)
                summary_df$y_max[i] <- if (is.finite(y_tmp)) y_tmp else 0
            }
            summary_df$comparison <- factor(summary_df$comparison,
                levels = comparison_levels)
            summary_df <- merge(
                summary_df,
                comparison_color_df,
                by = "comparison",
                all.x = TRUE,
                sort = FALSE
            )
            summary_df$comparison <- factor(summary_df$comparison,
                levels = comparison_levels)
            up_ann <- summary_df
            up_ann$x <- x_lim * 0.93
            up_ann$y <- summary_df$y_max * 0.97
            up_ann$label <- paste0("up: ", summary_df$n_up)
            up_ann$ann_color <- summary_df$up_color
            down_ann <- summary_df
            down_ann$x <- -x_lim * 0.93
            down_ann$y <- summary_df$y_max * 0.97
            down_ann$label <- paste0("down: ", summary_df$n_down)
            down_ann$ann_color <- summary_df$down_color

            label_df <- merge(
                label_df,
                comparison_color_df,
                by = "comparison",
                all.x = TRUE,
                sort = FALSE
            )
            label_df$comparison <- factor(label_df$comparison,
                levels = comparison_levels)
            label_df$label_color <- ifelse(
                label_df$direction == "up",
                label_df$up_color,
                label_df$down_color
            )

            p_v <- ggplot2::ggplot(df_v, ggplot2::aes(x = log2FoldChange,
                y = neglog10padj)) +
                ggplot2::geom_hline(
                    yintercept = -log10(max_adjusted_p_value),
                    linetype = "dotted", color = "#555555", linewidth = 0.45
                ) +
                ggplot2::geom_vline(
                    xintercept = c(-min_abs_log2_fold_change,
                        min_abs_log2_fold_change),
                    linetype = "dotted", color = "#555555", linewidth = 0.45
                ) +
                ggplot2::geom_point(
                    data = df_v[df_v$direction == "ns", , drop = FALSE],
                    color = "#CCCCCC", size = 1.1, alpha = 0.45
                ) +
                ggplot2::geom_point(
                    data = df_v[df_v$direction != "ns", , drop = FALSE],
                    ggplot2::aes(color = point_color),
                    size = 1.8,
                    alpha = 0.90,
                    show.legend = FALSE
                )

            if (nrow(label_df) > 0L) {
                if (requireNamespace("ggrepel", quietly = TRUE)) {
                    if (nrow(label_df[label_df$direction == "up", ,
                        drop = FALSE]) > 0L) {
                        p_v <- p_v + ggrepel::geom_text_repel(
                            data = label_df[label_df$direction == "up", ,
                                drop = FALSE],
                            ggplot2::aes(label = gene, color = label_color),
                            size = 2.8,
                            fontface = "italic",
                            segment.size = 0.25,
                            segment.color = "#777777",
                            box.padding = 0.45,
                            point.padding = 0.2,
                            max.overlaps = Inf,
                            min.segment.length = 0,
                            nudge_x = 0.4,
                            nudge_y = 0.5
                        )
                    }
                    if (nrow(label_df[label_df$direction == "down", ,
                        drop = FALSE]) > 0L) {
                        p_v <- p_v + ggrepel::geom_text_repel(
                            data = label_df[label_df$direction == "down", ,
                                drop = FALSE],
                            ggplot2::aes(label = gene, color = label_color),
                            size = 2.8,
                            fontface = "italic",
                            segment.size = 0.25,
                            segment.color = "#777777",
                            box.padding = 0.45,
                            point.padding = 0.2,
                            max.overlaps = Inf,
                            min.segment.length = 0,
                            nudge_x = -0.4,
                            nudge_y = 0.5
                        )
                    }
                } else {
                    p_v <- p_v +
                        ggplot2::geom_text(
                            data = label_df,
                            ggplot2::aes(label = gene, color = label_color),
                            size = 2.8,
                            fontface = "italic",
                            nudge_x = ifelse(label_df$direction == "up", 0.4,
                                -0.4),
                            nudge_y = 0.5,
                            show.legend = FALSE
                        )
                }
            }

            p_v <- p_v +
                ggplot2::geom_text(
                    data = up_ann,
                    ggplot2::aes(x = x, y = y, label = label,
                        color = ann_color),
                    inherit.aes = FALSE,
                    hjust = 1,
                    size = 3.5,
                    fontface = "bold",
                    show.legend = FALSE
                ) +
                ggplot2::geom_text(
                    data = down_ann,
                    ggplot2::aes(x = x, y = y, label = label,
                        color = ann_color),
                    inherit.aes = FALSE,
                    hjust = 0,
                    size = 3.5,
                    fontface = "bold",
                    show.legend = FALSE
                ) +
                ggplot2::labs(
                    x = expression(log[2] ~ "fold change"),
                    y = expression(-log[10] ~ "(adj. p-value)"),
                    caption = paste0(
                        "Thresholds: padj < ", max_adjusted_p_value,
                        "  |log2FC| > ", min_abs_log2_fold_change
                    )
                ) +
                ggplot2::scale_x_continuous(
                    limits = c(-x_lim, x_lim),
                    expand = ggplot2::expansion(0.02)
                ) +
                ggplot2::scale_y_continuous(
                    expand = ggplot2::expansion(mult = c(0.01, 0.07))
                ) +
                ggplot2::scale_color_identity() +
                .recordseq_theme_volcano()
            if (length(comparison_levels) > 1) {
                p_v <- p_v + ggplot2::facet_wrap(~comparison, scales = "free_y")
            }

            out$volcano <- p_v
        }
    }

    out
}

#' Plot Group-Level Summary Statistics
#'
#' Creates a summary bar plot (mean with SE bars) for selected sample-level
#' statistics, with individual sample points overlaid.
#'
#' @inheritParams recoRdseq.plot
#' @return A \code{ggplot2} object.
#' @examples
#' input_dir <- system.file("extdata", package = "recoRdseq")
#' rec <- recoRdseq.input(input_dir)
#' rec_pp <- recoRdseq.preprocess(rec, min_sample_counts = 1000)
#' group_col <-
#' colnames(as.data.frame(SummarizedExperiment::colData(rec_pp)))[1]
#' recoRdseq.plotStats(rec_pp, color_by = group_col)
#' @export
recoRdseq.plotStats <- function(recordseq_data,
                                color_by = NULL,
                                bar_value = "genomeCounts",
                                group_color_map = NULL) {
    recoRdseq.plot(
        recordseq_data = recordseq_data,
        plot_types = "bar",
        color_by = color_by,
        bar_value = bar_value,
        group_color_map = group_color_map
    )$bar
}

#' Plot Feature-Level Distributions
#'
#' Creates feature-level boxplots by group for selected features, with
#' individual sample points overlaid.
#'
#' @inheritParams recoRdseq.plot
#' @return A \code{ggplot2} object.
#' @examples
#' input_dir <- system.file("extdata", package = "recoRdseq")
#' rec <- recoRdseq.input(input_dir)
#' rec_pp <- recoRdseq.preprocess(rec, min_sample_counts = 1000)
#' genes <- rownames(SummarizedExperiment::assay(rec_pp, "genomeCounts"))[1:3]
#' group_col <-
#' colnames(as.data.frame(SummarizedExperiment::colData(rec_pp)))[1]
#' recoRdseq.plotFeatures(rec_pp, feature_ids = genes, color_by = group_col)
#' @export
recoRdseq.plotFeatures <- function(recordseq_data,
                                   feature_ids,
                                   feature_data_assay = NULL,
                                   color_by = NULL,
                                   group_color_map = NULL) {
    recoRdseq.plot(
        recordseq_data = recordseq_data,
        plot_types = "feature_bar",
        color_by = color_by,
        feature_ids = feature_ids,
        feature_data_assay = feature_data_assay,
        group_color_map = group_color_map
    )$feature_bar
}

#' Plot PCA
#'
#' Creates a PCA plot using selected assay data.
#'
#' @inheritParams recoRdseq.plot
#' @return A \code{ggplot2} object.
#' @examples
#' input_dir <- system.file("extdata", package = "recoRdseq")
#' rec <- recoRdseq.input(input_dir)
#' rec_pp <- recoRdseq.preprocess(rec, min_sample_counts = 1000)
#' group_col <-
#' colnames(as.data.frame(SummarizedExperiment::colData(rec_pp)))[1]
#' recoRdseq.plotPCA(rec_pp, color_by = group_col)
#' @export
recoRdseq.plotPCA <- function(recordseq_data,
                              data_assay = NULL,
                              color_by = NULL,
                              top_variable_features = 500,
                              group_color_map = NULL) {
    recoRdseq.plot(
        recordseq_data = recordseq_data,
        plot_types = "pca",
        data_assay = data_assay,
        color_by = color_by,
        top_variable_features = top_variable_features,
        group_color_map = group_color_map
    )$pca
}

#' Plot UMAP
#'
#' Creates a UMAP plot using selected assay data.
#'
#' @inheritParams recoRdseq.plot
#' @return A \code{ggplot2} object.
#' @examples
#' input_dir <- system.file("extdata", package = "recoRdseq")
#' rec <- recoRdseq.input(input_dir)
#' rec_pp <- recoRdseq.preprocess(rec, min_sample_counts = 1000)
#' group_col <-
#' colnames(as.data.frame(SummarizedExperiment::colData(rec_pp)))[1]
#' recoRdseq.plotUMAP(rec_pp, color_by = group_col)
#' @export
recoRdseq.plotUMAP <- function(recordseq_data,
                               data_assay = NULL,
                               color_by = NULL,
                               top_variable_features = 500,
                               group_color_map = NULL) {
    recoRdseq.plot(
        recordseq_data = recordseq_data,
        plot_types = "umap",
        data_assay = data_assay,
        color_by = color_by,
        top_variable_features = top_variable_features,
        group_color_map = group_color_map
    )$umap
}

#' Plot Heatmap
#'
#' Creates a clustered heatmap using selected assay data and feature-selection
#' strategy.
#'
#' @inheritParams recoRdseq.plot
#' @return A \code{pheatmap} object.
#' @examples
#' input_dir <- system.file("extdata", package = "recoRdseq")
#' rec <- recoRdseq.input(input_dir)
#' rec_pp <- recoRdseq.preprocess(rec, min_sample_counts = 1000)
#' group_col <-
#' colnames(as.data.frame(SummarizedExperiment::colData(rec_pp)))[1]
#' recoRdseq.plotHeatmap(rec_pp, color_by = group_col)
#' @export
recoRdseq.plotHeatmap <- function(recordseq_data,
                                  data_assay = NULL,
                                  color_by = NULL,
                                  top_variable_features = 500,
                                  heatmap_feature_source = c("top_variable",
                                      "deg", "custom"),
                                  heatmap_custom_features = NULL,
                                  heatmap_de_methods = NULL,
                                  heatmap_combine_methods = c("intersect",
                                      "union"),
                                  heatmap_max_adjusted_p_value = 0.05,
                                  heatmap_top_n = NULL,
                                  heatmap_n_features = NULL,
                                  group_color_map = NULL) {
    recoRdseq.plot(
        recordseq_data = recordseq_data,
        plot_types = "heatmap",
        data_assay = data_assay,
        color_by = color_by,
        top_variable_features = top_variable_features,
        heatmap_feature_source = heatmap_feature_source,
        heatmap_custom_features = heatmap_custom_features,
        heatmap_de_methods = heatmap_de_methods,
        heatmap_combine_methods = heatmap_combine_methods,
        heatmap_max_adjusted_p_value = heatmap_max_adjusted_p_value,
        heatmap_top_n = heatmap_top_n,
        heatmap_n_features = heatmap_n_features,
        group_color_map = group_color_map
    )$heatmap
}
