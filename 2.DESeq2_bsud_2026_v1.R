####################################################
####################################################
## DESeq2 analysis of B. sudanica exposure RNAseq ##
####################################################
####################################################

dir.create("/Users/tpennance/Documents/Documents - OCN-RES829-MBP/tpennanceWU/R_folder/mRNA/mRNA_analysis_v2026/DESeq2_results/", showWarnings = TRUE, recursive = TRUE)
setwd("/Users/tpennance/Documents/Documents - OCN-RES829-MBP/tpennanceWU/R_folder/mRNA/mRNA_analysis_v2026/DESeq2_results/")
dir.create("figures", showWarnings = TRUE, recursive = TRUE)

###############################################
## Load packages
###############################################
#if (!require("BiocManager", quietly = TRUE))
#  install.packages("BiocManager")
#BiocManager::install("DESeq2")
library(DESeq2)
#BiocManager::install("apeglm")
library(apeglm)
library(dplyr)
library(tidyr)
library(tidyverse)
library(readxl)
library(writexl)
library(RColorBrewer)
library(edgeR)
library(purrr)

###############################################
## Load count matrix
###############################################

raw_counts <- read.table("/Users/tpennance/Documents/Documents - OCN-RES829-MBP/tpennanceWU/PostDoc/RESEARCH_PROPOSALS/Transcriptomics/data/Counts_Bsud_RF/All_reads.count", sep = "\t", header = TRUE, row.names = "GenID")

###############################################
## Experimental groups
###############################################

Groups <- factor(c("C24","C24","C24","C24","C24","C24","C24","C72","C72","C72","C72","C72","C72","C72","C72","C72","C72","C8","C8","C8","C8","C8","C8","K24","K24","K24","K24","K24","K24","K24","K24","K24","K24","K24","K24","K24","K24","K24","K24","K24","K24","K24","K72","K72","K72","K72Sm","K72Sm","K72Sm","K72Sm","K72","K72Sm","K72Sm","K72","K72Sm","K72Sm","K72Sm","K72Sm","K72","K72Sm","K72","K8","K8","K8","K8","K8","K8","K8","K8","K8","K8","K8","K8","K8","K8","K8","K8","K8","K8","N24","N24","N24","N24","N24","N72","N72","N72","N72","N72","N72","N72","N72","N8","N8","N8","N8","N8","N8","N8","N8","N8"))


###############################################
## Metadata dataframe
###############################################

sample_info <- data.frame(
  row.names = colnames(raw_counts),
  Groups = Groups
)

###############################################
## Create DESeqDataSet
###############################################

dds <- DESeqDataSetFromMatrix(
  countData = raw_counts,
  colData = sample_info,
  design = ~ Groups
)

###############################################
## Filter low count genes, which keep genes with counts ≥10 in at least 2 samples
###############################################
#keep <- rowSums(counts(dds) >= 10) >= 2
#dds <- dds[keep, ]

###############################################
## Filter genes using same edgeR expression
###############################################
dge <- DGEList(counts = raw_counts, group = Groups)
# filterByExpr() is an edgeR adaptive RNA-seq filtering method that: considers library sizes, group structure, minimum CPM requirements, replication within groups.
# It is more sophisticated than a simple raw count threshold.
# Effectively it retains genes with: enough counts, in enough samples.
keep <- filterByExpr(dge, group = Groups)

dds <- dds[keep, ]

###############################################
## Run DESeq2
###############################################

dds <- DESeq(dds)

###############################################
## Variance stabilized transformation for PCA
###############################################

vsd <- vst(dds, blind = FALSE)

###############################################
## PCA plot
###############################################

pdf('figures/BSUD_transcriptomics_ALL_PCA_DESeq2.pdf', width = 10, height = 6.5, useDingbats = FALSE)
blues <- brewer.pal(3, "Blues")
oranges <- brewer.pal(6, "Oranges")
greens <- brewer.pal(4, "Greens")
group_colors <- c(blues, oranges, greens)
plotPCA(vsd, intgroup = "Groups")
dev.off()

# tidy up
rm(blues, oranges, greens, group_colors)

###############################################
## Create output directories
###############################################

dir.create("PW_DE_tables", showWarnings = TRUE)
dir.create("PW_MA_plots", showWarnings = TRUE)

###############################################
###############################################
## FUNCTION FOR PAIRWISE COMPARISONS
###############################################
###############################################

run_deseq_pairwise <- function(dds,
                               group1,
                               group2,
                               comparison_name,
                               alpha_value = 0.05,
                               shrink = FALSE) {
  
  ###########################################
  ## Run DESeq2 results
  ###########################################
  
  res <- results(
    dds,
    contrast = c("Groups", group1, group2),
    alpha = alpha_value
  )
  
  ###########################################
  ## Optional shrinkage
  ###########################################
  
  if(shrink == TRUE){
    
    coef_name <- resultsNames(dds)[grep(
      paste0(group1, "_vs_", group2),
      resultsNames(dds)
    )]
    
    res <- lfcShrink(
      dds,
      coef = coef_name,
      type = "apeglm"
    )
  }
  
  ###########################################
  ## Convert to dataframe
  ###########################################
  
  res_df <- as.data.frame(res)
  
  res_df <- cbind(
    geneID = rownames(res_df),
    res_df
  )
  
  ###########################################
  ## Order by adjusted p-value
  ###########################################
  
  res_df <- res_df %>%
    arrange(padj)
  
  ###########################################
  ## Write full results table
  ###########################################
  
  write.table(
    res_df,
    file = paste0(
      "PW_DE_tables/Results_",
      comparison_name,
      "_DESeq2.tab"
    ),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )
  
  ###########################################
  ## Summary of DE genes
  ###########################################
  
  sig_genes <- res_df %>%
    filter(!is.na(padj)) %>%
    filter(padj < alpha_value)
  
  upregulated <- sig_genes %>%
    filter(log2FoldChange > 0)
  
  downregulated <- sig_genes %>%
    filter(log2FoldChange < 0)
  
  cat("\n")
  cat("#################################\n")
  cat(comparison_name, "\n")
  cat("FDR <", alpha_value, "\n")
  cat("Upregulated:", nrow(upregulated), "\n")
  cat("Downregulated:", nrow(downregulated), "\n")
  cat("#################################\n")
  
  ###########################################
  ## MA plot
  ###########################################
  
  pdf(
    paste0(
      "PW_MA_plots/",
      comparison_name,
      "_MAplot.pdf"
    ),
    width = 5,
    height = 5,
    useDingbats = FALSE
  )
  
  plotMA(res, ylim = c(-8, 8))
  
  abline(h = c(-1,1), col = "blue")
  
  dev.off()
  
  ###########################################
  ## Return dataframe
  ###########################################
  
  return(res_df)
}

###############################################
###############################################
## RUN ALL COMPARISONS
###############################################
###############################################

###############################################
## 8 hours
###############################################

C8vsK8_res <- run_deseq_pairwise(
  dds,
  "C8",
  "K8",
  "C8vsK8",
  alpha_value = 0.05
)

C8vsN8_res <- run_deseq_pairwise(
  dds,
  "C8",
  "N8",
  "C8vsN8",
  alpha_value = 0.05
)

###############################################
## 24 hours
###############################################

C24vsK24_res <- run_deseq_pairwise(
  dds,
  "C24",
  "K24",
  "C24vsK24",
  alpha_value = 0.05
)

C24vsN24_res <- run_deseq_pairwise(
  dds,
  "C24",
  "N24",
  "C24vsN24",
  alpha_value = 0.05
)

###############################################
## 72 hours
###############################################

C72vsK72_res <- run_deseq_pairwise(
  dds,
  "C72",
  "K72",
  "C72vsK72",
  alpha_value = 0.05
)

C72vsK72Sm_res <- run_deseq_pairwise(
  dds,
  "C72",
  "K72Sm",
  "C72vsK72Sm",
  alpha_value = 0.05
)

C72vsN72_res <- run_deseq_pairwise(
  dds,
  "C72",
  "N72",
  "C72vsN72",
  alpha_value = 0.05
)

###############################################
###############################################
## GENERATE MERGED TABLES
###############################################
###############################################

###############################################
## Helper function
###############################################

prepare_merge_table <- function(df, comparison_name, padj_threshold){
  
  df2 <- df %>%
    filter(!is.na(padj)) %>%
    filter(padj < padj_threshold)
  
  colnames(df2)[-1] <- paste0(
    colnames(df2)[-1],
    "_",
    comparison_name
  )
  
  return(df2)
}

###############################################
## p < 0.001 tables
###############################################

C8vsK8_p0001 <- prepare_merge_table(C8vsK8_res, "C8vsK8", 0.001)
C8vsN8_p0001 <- prepare_merge_table(C8vsN8_res, "C8vsN8", 0.001)

C24vsK24_p0001 <- prepare_merge_table(C24vsK24_res, "C24vsK24", 0.001)
C24vsN24_p0001 <- prepare_merge_table(C24vsN24_res, "C24vsN24", 0.001)

C72vsK72_p0001 <- prepare_merge_table(C72vsK72_res, "C72vsK72", 0.001)
C72vsK72Sm_p0001 <- prepare_merge_table(C72vsK72Sm_res, "C72vsK72Sm", 0.001)
C72vsN72_p0001 <- prepare_merge_table(C72vsN72_res, "C72vsN72", 0.001)

###############################################
## Merge p < 0.001
###############################################

ALL_DE_pwcomp_p0.001_DESeq2 <- list(
  C8vsK8_p0001,
  C8vsN8_p0001,
  C24vsK24_p0001,
  C24vsN24_p0001,
  C72vsK72_p0001,
  C72vsK72Sm_p0001,
  C72vsN72_p0001
) %>%
  purrr::reduce(full_join, by = "geneID")

write.table(
  ALL_DE_pwcomp_p0.001_DESeq2,
  file = "PW_DE_tables/ALL_DE_pwcomp_p0.001_DESeq2.tab",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

###############################################
## p < 0.05 tables
###############################################

C8vsK8_p005 <- prepare_merge_table(C8vsK8_res, "C8vsK8", 0.05)
C8vsN8_p005 <- prepare_merge_table(C8vsN8_res, "C8vsN8", 0.05)

C24vsK24_p005 <- prepare_merge_table(C24vsK24_res, "C24vsK24", 0.05)
C24vsN24_p005 <- prepare_merge_table(C24vsN24_res, "C24vsN24", 0.05)

C72vsK72_p005 <- prepare_merge_table(C72vsK72_res, "C72vsK72", 0.05)
C72vsK72Sm_p005 <- prepare_merge_table(C72vsK72Sm_res, "C72vsK72Sm", 0.05)
C72vsN72_p005 <- prepare_merge_table(C72vsN72_res, "C72vsN72", 0.05)

###############################################
## Merge p < 0.05
###############################################

ALL_DE_pwcomp_p0.05_DESeq2 <- list(
  C8vsK8_p005,
  C8vsN8_p005,
  C24vsK24_p005,
  C24vsN24_p005,
  C72vsK72_p005,
  C72vsK72Sm_p005,
  C72vsN72_p005
) %>%
  purrr::reduce(full_join, by = "geneID")

write.table(
  ALL_DE_pwcomp_p0.05_DESeq2,
  file = "PW_DE_tables/ALL_DE_pwcomp_p0.05_DESeq2.tab",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)


