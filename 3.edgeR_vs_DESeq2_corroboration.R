############################################################
############################################################
## edgeR vs DESeq2 corroboration analysis
## Tom Pennance
############################################################
############################################################

setwd("/Users/tpennance/Documents/Documents - OCN-RES829-MBP/tpennanceWU/R_folder/mRNA/mRNA_analysis_v2026/")

############################################################
## Load libraries
############################################################

library(dplyr)
library(tidyr)
library(tidyverse)
library(readxl)
library(writexl)
library(ggplot2)
library(ggrepel)
library(VennDiagram)
#library(UpSetR)
library(patchwork)
library(gridExtra)

############################################################
## Create output directories
############################################################

dir.create("edgeR_vs_DESeq2", showWarnings = FALSE)

dir.create("edgeR_vs_DESeq2/Overlap_tables", showWarnings = FALSE)
dir.create("edgeR_vs_DESeq2/Correlation_tables", showWarnings = FALSE)
dir.create("edgeR_vs_DESeq2/Shared_DEGs", showWarnings = FALSE)

dir.create("edgeR_vs_DESeq2/Figures", showWarnings = FALSE)
dir.create("edgeR_vs_DESeq2/Figures/Venn", showWarnings = FALSE)
dir.create("edgeR_vs_DESeq2/Figures/Correlation", showWarnings = FALSE)
#dir.create("edgeR_vs_DESeq2/Figures/UpSet", showWarnings = FALSE)

############################################################
## Load merged DEG tables
############################################################

edgeR_005 <- read.delim(
  "EdgeR_results/PW_DE_tables/ALL_DE_pwcomp_p0.05.tab",
  header = TRUE
)

DESeq2_005 <- read.delim(
  "DESeq2_results/PW_DE_tables/ALL_DE_pwcomp_p0.05_DESeq2.tab",
  header = TRUE
)

############################################################
## Define comparisons
############################################################

comparisons <- c(
  "C8vsK8",
  "C8vsN8",
  "C24vsK24",
  "C24vsN24",
  "C72vsK72",
  "C72vsK72Sm",
  "C72vsN72"
)

############################################################
############################################################
## FUNCTION FOR CORROBORATION ANALYSIS
############################################################
############################################################

analyse_comparison <- function(comp){
  
  cat("\n")
  cat("#########################################\n")
  cat("Processing:", comp, "\n")
  cat("#########################################\n")
  
  ##########################################################
  ## Extract edgeR columns
  ##########################################################
  
  edgeR_cols <- grep(
    paste0("_", comp, "$"),
    colnames(edgeR_005),
    value = TRUE
  )
  
  edgeR_sub <- edgeR_005 %>%
    select(geneID, all_of(edgeR_cols))
  
  ##########################################################
  ## Extract DESeq2 columns
  ##########################################################
  
  DESeq2_cols <- grep(
    paste0("_", comp, "$"),
    colnames(DESeq2_005),
    value = TRUE
  )
  
  DESeq2_sub <- DESeq2_005 %>%
    select(geneID, all_of(DESeq2_cols))
  
  ##########################################################
  ## Rename columns
  ##########################################################
  
  colnames(edgeR_sub) <- gsub(
    paste0("_", comp),
    "_edgeR",
    colnames(edgeR_sub)
  )
  
  colnames(DESeq2_sub) <- gsub(
    paste0("_", comp),
    "_DESeq2",
    colnames(DESeq2_sub)
  )
  
  ##########################################################
  ## Merge datasets
  ##########################################################
  
  merged_df <- full_join(
    edgeR_sub,
    DESeq2_sub,
    by = "geneID"
  )
  
  ##########################################################
  ## Save merged dataframe
  ##########################################################
  
  write.table(
    merged_df,
    file = paste0(
      "edgeR_vs_DESeq2/Overlap_tables/",
      comp,
      "_merged_edgeR_DESeq2.tab"
    ),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )
  
  ##########################################################
  ## Identify DEG overlap
  ##########################################################
  
  edgeR_genes <- merged_df %>%
    filter(!is.na(FDR_edgeR)) %>%
    pull(geneID)
  
  DESeq2_genes <- merged_df %>%
    filter(!is.na(padj_DESeq2)) %>%
    pull(geneID)
  
  shared_genes <- intersect(edgeR_genes, DESeq2_genes)
  
  edgeR_only <- setdiff(edgeR_genes, DESeq2_genes)
  
  DESeq2_only <- setdiff(DESeq2_genes, edgeR_genes)
  
  ##########################################################
  ## Overlap summary table
  ##########################################################
  
  overlap_summary <- data.frame(
    Comparison = comp,
    edgeR_only = length(edgeR_only),
    DESeq2_only = length(DESeq2_only),
    Shared = length(shared_genes),
    edgeR_total = length(edgeR_genes),
    DESeq2_total = length(DESeq2_genes)
  )
  
  write.table(
    overlap_summary,
    file = paste0(
      "edgeR_vs_DESeq2/Overlap_tables/",
      comp,
      "_overlap_summary.tab"
    ),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )
  
  ##########################################################
  ## Save high confidence DEGs
  ##########################################################
  
  high_confidence_DEGs <- merged_df %>%
    filter(geneID %in% shared_genes)
  
  write.table(
    high_confidence_DEGs,
    file = paste0(
      "edgeR_vs_DESeq2/Shared_DEGs/",
      comp,
      "_high_confidence_DEGs.tab"
    ),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )
  
  ##########################################################
  ## Direction concordance
  ##########################################################
  
  concordance_df <- high_confidence_DEGs %>%
    filter(
      !is.na(logFC_edgeR),
      !is.na(log2FoldChange_DESeq2)
    ) %>%
    mutate(
      Direction_edgeR = ifelse(logFC_edgeR > 0, "UP", "DOWN"),
      Direction_DESeq2 = ifelse(log2FoldChange_DESeq2 > 0, "UP", "DOWN"),
      Concordant = ifelse(
        Direction_edgeR == Direction_DESeq2,
        "YES",
        "NO"
      )
    )
  
  concordance_summary <- concordance_df %>%
    group_by(Concordant) %>%
    summarise(n = n())
  
  write.table(
    concordance_df,
    file = paste0(
      "edgeR_vs_DESeq2/Correlation_tables/",
      comp,
      "_direction_concordance.tab"
    ),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )
  
  ##########################################################
  ## Fold change correlation
  ##########################################################
  
  correlation_df <- merged_df %>%
    filter(
      !is.na(logFC_edgeR),
      !is.na(log2FoldChange_DESeq2)
    )
  
  if(nrow(correlation_df) >= 3){
    
    correlation_test <- cor.test(
      correlation_df$logFC_edgeR,
      correlation_df$log2FoldChange_DESeq2,
      method = "pearson"
    )
    
    correlation_summary <- data.frame(
      Comparison = comp,
      Pearson_r = correlation_test$estimate,
      pvalue = correlation_test$p.value,
      n_genes = nrow(correlation_df)
    )
    
    write.table(
      correlation_summary,
      file = paste0(
        "edgeR_vs_DESeq2/Correlation_tables/",
        comp,
        "_correlation_summary.tab"
      ),
      sep = "\t",
      row.names = FALSE,
      quote = FALSE
    )    
    
  } else {
    
    correlation_test <- NULL
    
    correlation_summary <- data.frame(
      Comparison = comp,
      Pearson_r = NA,
      pvalue = NA,
      n_genes = nrow(correlation_df)
    )
    
    message(
      paste0(
        "Skipping correlation for ",
        comp,
        " due to insufficient overlapping DEGs."
      )
    )
  }
  ##########################################################
  ## Correlation plot
  ##########################################################
  
  if(nrow(correlation_df) >= 3){
    
    p1 <- ggplot(
    correlation_df,
    aes(
      x = logFC_edgeR,
      y = log2FoldChange_DESeq2
    )
  ) +
    geom_point(alpha = 0.4, size = 1) +
    geom_smooth(method = "lm", se = FALSE, color = "red") +
    theme_bw() +
    labs(
      title = paste0(comp, "\nedgeR vs DESeq2 logFC"),
      subtitle = paste0(
        "Pearson r = ",
        round(correlation_test$estimate, 3)
      ),
      x = "edgeR logFC",
      y = "DESeq2 log2FC"
    )
  
  ggsave(
    filename = paste0(
      "edgeR_vs_DESeq2/Figures/Correlation/",
      comp,
      "_logFC_correlation.pdf"
    ),
    plot = p1,
    width = 6,
    height = 5
  )
  }
  
  ##########################################################
  ## Venn diagram
  ##########################################################
  
  venn.plot <- venn.diagram(
    x = list(
      edgeR = edgeR_genes,
      DESeq2 = DESeq2_genes
    ),
    filename = NULL,
    fill = c("steelblue", "darkorange"),
    alpha = 0.5,
    cex = 1.5,
    cat.cex = 1.5,
    main = paste0(comp, " DEG overlap")
  )
  
  pdf(
    paste0(
      "edgeR_vs_DESeq2/Figures/Venn/",
      comp,
      "_venn.pdf"
    ),
    width = 5,
    height = 5
  )
  
  grid.draw(venn.plot)
  
  dev.off()
  
  ##########################################################
  ## Return summaries
  ##########################################################
  
  return(list(
    overlap = overlap_summary,
    correlation = correlation_summary,
    concordance = concordance_summary
  ))
}

############################################################
############################################################
## RUN ALL COMPARISONS
############################################################
############################################################

results_list <- lapply(
  comparisons,
  analyse_comparison
)

############################################################
## Combine summaries
############################################################

ALL_overlap_summary <- bind_rows(
  lapply(results_list, function(x) x$overlap)
)

ALL_correlation_summary <- bind_rows(
  lapply(results_list, function(x) x$correlation)
)

ALL_concordance_summary <- bind_rows(
  lapply(results_list, function(x) x$concordance)
)

############################################################
## Save combined summary tables
############################################################

write.table(
  ALL_overlap_summary,
  file = "edgeR_vs_DESeq2/ALL_overlap_summary.tab",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

write.table(
  ALL_correlation_summary,
  file = "edgeR_vs_DESeq2/ALL_correlation_summary.tab",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

write.table(
  ALL_concordance_summary,
  file = "edgeR_vs_DESeq2/ALL_concordance_summary.tab",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

############################################################
############################################################
## OVERALL SUMMARY FIGURES
############################################################
############################################################

############################################################
## DEG overlap barplot
############################################################

overlap_long <- ALL_overlap_summary %>%
  select(
    Comparison,
    edgeR_only,
    DESeq2_only,
    Shared
  ) %>%
  pivot_longer(
    cols = -Comparison,
    names_to = "Category",
    values_to = "Count"
  )

p_overlap <- ggplot(
  overlap_long,
  aes(
    x = Comparison,
    y = Count,
    fill = Category
  )
) +
  geom_bar(stat = "identity") +
  theme_bw() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  ) +
  labs(
    title = "DEG overlap between edgeR and DESeq2"
  )

ggsave(
  "edgeR_vs_DESeq2/Figures/ALL_DEG_overlap_summary.pdf",
  p_overlap,
  width = 8,
  height = 5
)

############################################################
## Correlation summary plot
############################################################

p_corr <- ggplot(
  ALL_correlation_summary,
  aes(
    x = Comparison,
    y = Pearson_r
  )
) +
  geom_point(size = 4) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed"
  ) +
  ylim(0,1) +
  theme_bw() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  ) +
  labs(
    title = "edgeR vs DESeq2 fold-change correlations",
    y = "Pearson correlation"
  )

ggsave(
  "edgeR_vs_DESeq2/Figures/ALL_logFC_correlations.pdf",
  p_corr,
  width = 8,
  height = 5
)

