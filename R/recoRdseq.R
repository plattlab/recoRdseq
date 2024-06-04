## Load Packages ##
x <-
  c(
    "ggplot2",
    "ggthemes",
    "GGally",
    "limma",
    "pheatmap",
    "cluster",
    "DESeq2",
    "edgeR",
    "readxl",
    "reshape2",
    "RColorBrewer",
    "umap",
    "patchwork",
    "SummarizedExperiment",
    "dplyr",
    "ggpubr",
    "matrixStats"
  )
invisible(suppressMessages(lapply(x, require, character.only = TRUE)))

## UTILITIES

#' Return z-score standardized values
#'
#' This function takes in a numerical vector or matrix. It calculates and returns the z-score standardized value of each element.
#'
#'
#' @param x input vector or matrix
#' @param method the method for standardization, either 'mean' or 'median'. Default is 'mean'.
#' @return z-score standardized input
#' @export

zscorestandardize <- function(x, method = "mean")
{
  if (!is.numeric(x)) {
    stop('non numeric values!')
  }
 
  if (method == "mean") {
    (x - mean(x)) / sd(x)
  } else if (method == "median") {
    mad_value <- mad(x, constant = 1.4826) # Median Absolute Deviation
    (x - median(x)) / mad_value
  } else {
    stop('Invalid method. Choose either "mean" or "median".')
  }
}

#' Find replicates
#' 
#' This function takes in a metadata matrix and returns a vector of unique integer identifiers for each unique metadata row.
#' 
#' @param metaData A data frame containing metadata for the samples in the data matrix.
#' @return A vector of unique integer identifiers for each unique metadata row.
.findreplicates <- function(metaData) {
  # Collapse metadata rows into a single string if there are multiple columns
  metaData_collapsed <- if (ncol(metaData) > 1) {
    apply(metaData, 1, paste0, collapse = "")
  } else {
    as.vector(metaData[, 1])
  }
  
  # Create a mapping of unique collapsed metadata to unique integer identifiers
  unique_meta <- unique(metaData_collapsed)
  mapmetaData <- data.frame(d = unique_meta, n = seq_along(unique_meta))
  
  # Match collapsed metadata to their corresponding identifiers
  replicates <- mapmetaData$n[match(metaData_collapsed, mapmetaData$d)]
  
  return(replicates)
}


#' Remove Outliers
#'
#' This function identifies and removes outliers from the data based on z-scores.
#'
#' @param data A numerical matrix where columns correspond to samples.
#' @param metaData A data frame containing metadata for the samples in the data matrix.
#' @param max_z_score A numerical value specifying the maximum z-score to be considered as non-outlier. Default is 3.
#' @return A list containing the filtered data matrix and the filtered metadata.

.removeOutliers <- function(data, metaData, max_z_score = 3, method = "median") {
  
  # Find replicates using the metaData
  replicates <- .findreplicates(metaData)
  
  # Order the metaData based on replicates
  metaData <- metaData[order(replicates), , drop = FALSE]
  
  # Order the data matrix columns to match the ordered metaData
  data <- data[, rownames(metaData)]
  
  # Sort replicates
  replicates <- sort(replicates)
  
  # Create a data frame with replicates and column sums of the data matrix
  rep_rm <- data.frame(replicates, colSums(data))
  rownames(rep_rm) <- rownames(metaData)
  
  # Get unique replicates
  replicates <- unique(replicates)
  
  # Initialize vector to store z-scores
  Z <- c()
  
  # Calculate z-scores for each replicate group using zscorestandardize
  for (i in 1:length(replicates)) {
    replicate_data <- rep_rm[which(rep_rm[, 1] == replicates[i]), 2]
    z_scores <- zscorestandardize(replicate_data, method)
    Z <- c(Z, z_scores)
  }
  
  # Initialize vector to store indices of outliers
  k <- c()
  
  # Identify outliers based on z-scores and the max_z_score threshold
  for (i in 1:length(Z)) {
    if (abs(Z[i]) > max_z_score) {
      replicate_group <- rep_rm$replicates[i]
      group_data <- rep_rm[which(rep_rm$replicates == replicate_group), 2]
      
      if ((mean(group_data) - rep_rm[i, 2]) > 0.25 * mean(group_data)) {
        k <- c(k, i)
      }
    }
  }
  
  # Remove outliers from metaData if any are found
  if (length(k) > 0) {
    metaData <- metaData[-k, , drop = FALSE]
  }
  
  # Filter data to match the cleaned metaData
  data <- data[, rownames(metaData)]
  
  # Return the filtered data and metaData as a list
  list(data, metaData)
}

#' Create SummarizedExperiment Object
#'
#' This function reads genome counts, metadata, and optionally summary statistics and plasmid counts.
#' It creates a SummarizedExperiment object with genomeCounts as an assay, optionally including summaryStats as row data, and plasmidCounts as another assay.
#'
#' @param genomeCounts A string specifying the path to the genome counts file (e.g., "countsMatrices/genomeCounts.txt").
#' @param metaData A string specifying the path to the metadata file (e.g., "metaData.txt").
#' @param summaryStats An optional string specifying the path to the summary statistics file (e.g., "countsMatrices/summaryStats.txt").
#' @param plasmidCounts An optional string specifying the path to the plasmid counts file (e.g., "countsMatrices/plasmidCounts.txt").
#' @return A SummarizedExperiment object containing genome counts as assays, metadata as row metadata, and optionally summary statistics as column data and plasmid counts as another assay.
#' @import SummarizedExperiment
#' @export
recoRdseq.input <- function(genomeCounts, metaData, summaryStats = NULL, plasmidCounts = NULL) {
  # Read genome counts data
  rec <- as.data.frame(read.table(genomeCounts, header = TRUE, sep = '\t', check.names = FALSE, row.names = 1))
  
  # Read metadata
  recd <- as.data.frame(read.table(metaData, header = TRUE, row.names = 1))
  
  # Initialize the assays list with genome counts
  assays_list <- list(genomeCounts = as.matrix(rec))
  
  # Read and process summary statistics if provided
  if (!is.null(summaryStats)) {
    recss <- as.data.frame(read.table(summaryStats, header = TRUE))
    recss <- recss[recss$sampleName %in% rownames(recd), ]
    rownames(recss) <- recss[, 1]
    recss <- recss[rownames(recd), -1]
    colData <- recss
  } else {
    colData <- NULL
  }
  
  # Read and process plasmid counts if provided
  if (!is.null(plasmidCounts)) {
    plasmid_rec <- as.data.frame(read.table(plasmidCounts, header = TRUE, sep = '\t', check.names = FALSE, row.names = 1))
    assays_list$plasmidCounts <- as.matrix(plasmid_rec)
  }
  
  # Create SummarizedExperiment object
  se <- SummarizedExperiment(assays = assays_list,
                             rowData = recd,
                             colData = colData)
  
  return(se)
}

# Example usage:
# rec <- createSummarizedExperiment("countsMatrices/genomeCounts.txt", "metaData.txt", "countsMatrices/summaryStats.txt", "countsMatrices/plasmidCounts.txt")





#' Preprocess data for Record-seq analysis
#'
#' This function takes in a counts matrix, a metaData matrix, and (optional) a matrix of cumulative counts per sample.
#' It filters and sorts samples in the counts matrices based on the metaData matrix. Further, it removes samples with a
#' cumulative count below minCountsPerSample, and filters lowly expressed genes in the lowest quartile. It outputs a
#' list, where the first element is the pre-processed counts matrix, second element is the metaData matrix, and third (optional)
#' is the processed cumulative counts matrix.
#' @param data input counts matrix as data frame; rows = genes, cols = samples
#' @param metaData input metaData matrix as data frame; rows = samples, cols = metaData factors
#' @param totalCounts input cumulative counts matrix as data frame; rows = samples, cols = type of counts
#' @param minCountsPerSample minimum cumulative counts per sample
#' @return list of pre-processed files
#' @export

recoRdseq.preprocess <-
  function(data,
           metaData,
           totalCounts,
           minCountsPerSample = 1000,
           removeLowestGenePercent = 25) {
    rownames(data) <- data[, 1]
    data <- data[, -c(1:6)]
    rownames(metaData) <- as.character(metaData[, 1])
    metaData <- metaData[, -1, drop = FALSE]
    for (i in 1:length(rownames(metaData))) {
      colnames(data)[which(grepl(paste0("_", rownames(metaData)[i], "_"), colnames(data)))] <-
        rownames(metaData)[i]
    }
    data <-
      data[which(rowSums(data) > as.numeric(quantile(rowSums(data), probs = seq(0, 1, 0.01))[paste0(removeLowestGenePercent, "%")])), ]
    data <- data[, rownames(metaData)]
    idx <- which(colSums(data) < minCountsPerSample)
    if (length(idx) > 0) {
      metaData <- metaData[-idx, , drop = FALSE]
      data <- data[, -idx]
    }
    DEList <- .removeOutliers(data, metaData)
    if (!missing(totalCounts)) {
      metaData <- DEList[[2]]
      totalCounts <- totalCounts[rownames(metaData), ]
      DEList <- list(data, metaData, totalCounts)
    }
    DEList
  }

#' Find differentially expressed genes using Record-seq data
#'
#' This function takes in a counts matrix, a metaData matrix, (optional) a metaDataFormula and a differential expression (DE) tool.
#' It outputs a data frame with the logFC and p-adj value for differential expression for each gene generated by the DE tool.
#' @param data input counts matrix as data frame; rows = genes, cols = samples
#' @param metaData input metaData matrix as data frame; rows = samples, cols = metaData factors
#' @param metaDataFormula any permitted combination of metaData factors in the metaData matrix, starting with "~", eg: "~Treatment+Time"
#' @param tool package for Differential expression. can be 'DESeq2', 'edgeR'
#' @return data frame of genes with differential expression information
#' @export

recoRdseq.DE <-
  function(data,
           metaData,
           metaDataFormula,
           tool = "DESeq2",
           independentFiltering = TRUE)
  {
    if (tool == 'DESeq2') {
      out <-
        .deseq(
          data,
          metaData,
          metaDataFormula,
          output = "result",
          independentFiltering = independentFiltering
        )
    }
    else if (tool == 'edgeR') {
      out <- .edger(data, metaData, metaDataFormula, output = "result")
    }
    # else if(tool=='baySeq'){
    #   replicates<-.findreplicates(metaData)
    #   out<-.bayseq(data, replicates, metaData)
    # }
    else{
      stop("invalid DE tool choice!")
    }
  }

#' Normalize and transform Record-seq counts data
#'
#' This function takes in a counts matrix, a metaData matrix, and a transformation.
#' It outputs a transformed counts matrix using the specified transformation.
#' @param data input counts matrix as data frame; rows = genes, cols = samples
#' @param metaData input metaData matrix as data frame; rows = samples, cols = metaData factors
#' @param transformation "log2" (general log2-transformation), "rlog" (regularized log from DESeq2), "vst" (variance stabilizing transform from DESeq2), "sizeFactorNorm"(normalization using DESeq2 size factors), "tmm" (trimmed mean of m normalization followed by log2 transform), "thinCounts" (downsampling followed by log2 transform)
#' @return transformed counts matrix
#' @export

recoRdseq.transform <- function(data, metaData, transformation = 'vst')
{
  if (transformation == "log2") {
    # log2 table of counts data
    data_transformed <-
      as.data.frame(apply(data, c(1, 2), function(x)
        log2(x + 1)))
  } else if (transformation == "rlog") {
    data_transformed <- .deseq(data, metaData, output = "rlog")
  } else if (transformation == "vst") {
    data_transformed <- .deseq(data, metaData, output = "vst")
  } else if (transformation == "tmm") {
    data_transformed <- .edger(data, metaData, output = "tmm")
    data_transformed <-
      as.data.frame(apply(data_transformed, c(1, 2), function(x)
        log2(x + 1)))
  } else if (transformation == "thinCounts") {
    minLibSize <-
      min(colSums(data, na.rm = FALSE, dims = 1), na.rm = FALSE)
    data_transformed <-
      thinCounts(data, prob = NULL, target.size = minLibSize)
    data_transformed <-
      as.data.frame(apply(data_transformed, c(1, 2), function(x)
        log2(x + 1)))
  } else if (transformation == "sizeFactorNorm") {
    data_transformed <- .deseq(data, metaData, output = "sizeFactorNorm")
  }
  data_transformed
}

.deseq <-
  function(data,
           metaData,
           metaDataFormula,
           output = "result",
           independentFiltering = TRUE,
           lfcshrinkage = TRUE)
    ## output can also be "rlog" for rlog transformed counts
  {
    data <- apply(data, c(1, 2), round)
    colData <- data.frame(row.names = rownames(metaData))
    for (i in 1:dim(metaData)[2]) {
      colData[, i] <- as.factor(metaData[, i])
    }
    colnames(colData) <- colnames(metaData)
    if (missing(metaDataFormula)) {
      if (length(colnames(colData)) == 1) {
        metaDataFormula = paste0("~", colnames(colData))
      } else {
        metaDataFormula = paste0("~", colnames(colData)[1])
      }
    }
    dds <-
      DESeqDataSetFromMatrix(
        countData = data,
        colData = colData,
        metaData = formula(metaDataFormula)
      )
    if (dim(metaData)[2] == 1 & length(unique(metaData[, 1])) == 2) {
      dds <- DESeq(dds) ## Wald test for pairwise
    } else {
      dds <-
        DESeq(
          dds,
          test = "LRT",
          reduced =  ~ 1,
          useT = TRUE,
          minmu = 1e-6,
          minReplicatesForReplace = Inf
        ) ## Likelihood ratio test for multiple groups/factors
    }
    if (output == "result") {
      if (length(unique(metaData[, 1])) == 2) {
        res <- results(dds, independentFiltering = independentFiltering)
        if (lfcshrinkage) {
          res <-
            lfcShrink(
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
          res_temp <-
            results(
              dds,
              contrast = c(
                colnames(colData)[1],
                levels(colData[, 1])[c],
                levels(colData[, 1])[1]
              ),
              independentFiltering = independentFiltering
            )
          if (lfcshrinkage) {
            res_temp <-
              lfcShrink(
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

            colnames(res)[2] <-
              paste0("log2FoldChange.",
                     levels(colData[, 1])[c],
                     "_vs_",
                     levels(colData[, 1])[1])
          } else {
            res$V1 <- res_temp$log2FoldChange
            colnames(res)[ncol(res)] <-
              paste0("log2FoldChange.",
                     levels(colData[, 1])[c],
                     "_vs_",
                     levels(colData[, 1])[1])
          }
        }
      }
      res <- res[order(res$padj), ]
      b <- match(rownames(res), rownames(data))
      out <- data.frame(geneID = rownames(res), order = b, res)
      out
    } else if (output == "rlog") {
      rld <- rlog(dds, blind = FALSE)
      data_tf <- as.data.frame(assay(rld))
      data_tf
    } else if (output == "vst") {
      vsd <- varianceStabilizingTransformation(dds, blind = FALSE)
      data_tf <- as.data.frame(assay(vsd))
      data_tf
    } else if (output == "sizeFactorNorm") {
      data_tf <- as.data.frame(assay(normTransform(dds)))
      data_tf
    }

  }


.edger <- function(data, metaData, metaDataFormula, output = "result")
{
  colData <- data.frame(row.names = rownames(metaData))
  for (i in 1:dim(metaData)[2]) {
    colData[, i] <- as.factor(metaData[, i])
  }
  colnames(colData) <- colnames(metaData)
  if (missing(metaDataFormula)) {
    if (length(colnames(colData)) == 1) {
      metaDataFormulaMatrix <-
        model.matrix(formula(paste0("~", colnames(colData))), colData)
    } else {
      metaDataFormulaMatrix <-
        model.matrix(formula(paste0("~", colnames(colData)[1])), colData)
    }
  } else {
    metaDataFormulaMatrix <- model.matrix(formula(metaDataFormula), colData)
  }
  y <- DGEList(data)
  y <- calcNormFactors(y, method = "TMMwzp")
  if (output == "result") {
    if (dim(metaData)[2] == 1 &
        length(unique(metaData[, 1])) == 2) {
      ## exact test for pairwise
      y <- estimateDisp(y, metaDataFormulaMatrix)
      fit <- glmQLFit(y, metaDataFormulaMatrix)
      qlf <- glmQLFTest(fit, coef = 2)
      qlf <- qlf$table
    } else {
      y <-
        estimateDisp(y, metaDataFormulaMatrix) ## GLM for multi-group/factor
      fit <- glmQLFit(y, metaDataFormulaMatrix)
      qlf <-
        glmQLFTest(fit, coef = 2:length(colnames(metaDataFormulaMatrix)))
      qlf <- qlf$table
    }
    padj <- p.adjust(qlf$PValue, method = 'BH')
    qlf <- data.frame(qlf, padj)
    oe <- order(qlf[, "padj"])
    res <- qlf[oe, ]
    baseMean <- rowMeans(t(t(data) / y$samples$norm.factors))
    b <- match(rownames(res), rownames(data))
    out <-
      data.frame(geneID = rownames(res),
                 order = b,
                 baseMean = baseMean[b],
                 res)
    out
  } else if (output == "tmm") {
    tmm <- as.data.frame(cpm(y))
    tmm
  }
}


.wilcoxon_test <- function(data, metadata, group) {
    # Ensure metadata is in the right format
    if (!is.data.frame(metadata) || !group %in% colnames(metadata)) {
        stop("Metadata must be a data frame with a valid group column.")
    }

    data <- recoRdseq.transform(data, metadata, transformation = "sizeFactorNorm")
    
    # Extract group information
    group_info <- metadata %>% select(!!sym(group))
    group_levels <- unique(group_info[[group]])
    
    if (length(group_levels) != 2) {
        stop("The group column must have exactly two unique values.")
    }
    
    # Get the indices of samples belonging to each group
    group1_indices <- which(group_info[[group]] == group_levels[1])
    group2_indices <- which(group_info[[group]] == group_levels[2])
    
    # Calculate means for log2 fold change
    median_group1 <- rowMedians(as.matrix(data[, group1_indices]))
    median_group2 <- rowMedians(as.matrix(data[, group2_indices]))

    mean_group1 <- rowMeans(as.matrix(data[, group1_indices]))
    mean_group2 <- rowMeans(as.matrix(data[, group2_indices]))
    
    # Calculate log2 fold change
    log2_fold_change <- log2(median_group2 + 0.5) - log2(median_group1 + 0.5)
    
    # Calculate number of zeros in each group
    zero_counts_group1 <- rowSums(data[, group1_indices] == 0)
    zero_counts_group2 <- rowSums(data[, group2_indices] == 0)
    
    # Determine the group with more zeros
    more_zeros_group <- ifelse(zero_counts_group1 > zero_counts_group2, "group1", "group2")

    skip <- c()

    for(row in rownames(data)){
      if (more_zeros_group[row] == "group1" && any(mean_group1[row] == 0)) {
            if (median_group2[row] <= quantile(median_group2, 0.25)) {
               skip <- c(skip, row)
            }
        } else if (more_zeros_group[row] == "group2" && any(mean_group2[row] == 0)) {
            if (median_group1[row] <= quantile(median_group1, 0.25)) {
              skip <- c(skip, row)
            }
        }
    }
    
    # Perform Wilcoxon rank-sum test for each gene
    wilcoxon_results <- apply(data, 1, function(gene_counts, row) {
        group1_counts <- gene_counts[group1_indices]
        group2_counts <- gene_counts[group2_indices]

        suppressWarnings(wilcox.test(group1_counts, group2_counts)$p.value)
    }, row = seq_len(nrow(data)))
    
    # Adjust p-values using the BH method
    adjusted_p_values <- p.adjust(wilcoxon_results, method = "BH")
    
    # Create a data frame with the results
    results_df <- data.frame(
        rownames = rownames(data),
        gene = rownames(data),
        log2FoldChange = log2_fold_change,
        p.value = NA,
        p.adj = NA
    )
    results_df[names(wilcoxon_results), "p.value"] <- wilcoxon_results
    results_df[names(adjusted_p_values), "p.adj"] <- adjusted_p_values

    
    return(results_df)
}


#' Filter top DE genes based on output of recoRdseq.DE function
#'
#' This function takes in the data frame generated by the recoRdseq.DE function, and filters genes based on p-adjusted value
#' @param genesDE data frame of genes with DE values generated by the recoRdseq.DE function
#' @param p maximum p-adj value
#' @param n maximum number of output genes (overrides p)
#' @return vector of DE genes
#' @export
recoRdseq.filterDEG <- function(genesDE, p = 0.05, n = NULL)
{
  if (is.null(n)) {
    ord <- which(genesDE$padj < p)
    as.character(genesDE$geneID[ord])
  } else {
    ord <- order(genesDE$padj)
    as.character(genesDE$geneID[ord[1:n]])
  }
}




theme_pub <- theme_minimal() +
  theme(
    legend.position = "bottom",
    legend.justification = "center",
    legend.margin = margin(0, 0, 0, 0),
    legend.box.margin = margin(-10, -10, -10, -10),
    legend.spacing.y =  unit(0, 'mm'),
    legend.box = 'vertical',
    legend.key.size = unit(0.1, "cm"),
    legend.key.width = unit(0.1, "cm"),
    legend.text = element_text(size = 8),
    text = element_text(size = 8),
    panel.grid.minor = element_blank(),
    axis.text = element_text(size = 8, colour = 'black'),
    panel.grid.major = element_line(
      size = 0.24,
      colour = 'gray1',
      linetype = 2
    )
  )
