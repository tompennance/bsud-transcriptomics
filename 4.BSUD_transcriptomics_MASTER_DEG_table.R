############################################################
############################################################
## BSUD_transcriptomics_MASTER_DEG_table.R
## Master DEG corroboration table
## edgeR + DESeq2 integrated analysis
## Tom Pennance
############################################################
############################################################

setwd("/Users/tpennance/Documents/Documents - OCN-RES829-MBP/tpennanceWU/R_folder/mRNA/mRNA_analysis_v2026/")

############################################################
## Load packages
############################################################

library(tidyverse)
library(dplyr)
library(stringr)
library(readxl)
library(writexl)

############################################################
## Output directory
############################################################

dir.create("MASTER_DEG_TABLE", showWarnings = FALSE)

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
## LOAD edgeR TABLES
############################################################
############################################################

load_edgeR_table <- function(comp){
  
  file_path <- paste0(
    "EdgeR_results/PW_DE_tables/Results_",
    comp,
    "_2024_11_11_test.tab"
  )
  
  df <- read.table(
    file_path,
    header = TRUE,
    sep = "\t"
  )
  
  colnames(df)[1] <- "geneID"
  
  new_column_names <- colnames(df)
  
  new_column_names[-1] <- paste0(
    new_column_names[-1],
    "_edgeR_",
    comp
  )
  
  colnames(df) <- new_column_names
  
  return(df)
}

############################################################
############################################################
## LOAD DESeq2 TABLES
############################################################
############################################################

load_DESeq2_table <- function(comp){
  
  file_path <- paste0(
    "DESeq2_results/PW_DE_tables/Results_",
    comp,
    "_DESeq2.tab"
  )
  
  df <- read.table(
    file_path,
    header = TRUE,
    sep = "\t"
  )
  
  new_column_names <- colnames(df)
  
  new_column_names[-1] <- paste0(
    new_column_names[-1],
    "_DESeq2_",
    comp
  )
  
  colnames(df) <- new_column_names
  
  return(df)
}

############################################################
############################################################
## LOAD ALL TABLES
############################################################
############################################################

edgeR_tables <- lapply(comparisons, load_edgeR_table)
names(edgeR_tables) <- comparisons

DESeq2_tables <- lapply(comparisons, load_DESeq2_table)
names(DESeq2_tables) <- comparisons

############################################################
############################################################
## CREATE MASTER GENE LIST
############################################################
############################################################

all_geneIDs <- unique(unlist(
  lapply(edgeR_tables, function(x) x$geneID)
))

master_df <- data.frame(
  geneID = all_geneIDs
)

############################################################
############################################################
## MERGE ALL edgeR TABLES
############################################################
############################################################

for(comp in comparisons){
  
  master_df <- merge(
    master_df,
    edgeR_tables[[comp]],
    by = "geneID",
    all.x = TRUE
  )
}

############################################################
############################################################
## MERGE ALL DESeq2 TABLES
############################################################
############################################################

for(comp in comparisons){
  
  master_df <- merge(
    master_df,
    DESeq2_tables[[comp]],
    by = "geneID",
    all.x = TRUE
  )
}

############################################################
############################################################
## FUNCTION TO ASSIGN DEG STATUS
############################################################
############################################################

assign_status <- function(logFC, FDR){
  
  case_when(
    is.na(FDR) ~ "Not_Sig",
    FDR < 0.05 & logFC < 0 ~ "Up",
    FDR < 0.05 & logFC > 0 ~ "Down",
    TRUE ~ "Not_Sig"
  )
}

############################################################
############################################################
## ADD INTERPRETATION COLUMNS
############################################################
############################################################

for(comp in comparisons){
  
  ##########################################################
  ## edgeR columns
  ##########################################################
  
  edgeR_logFC_col <- paste0("logFC_edgeR_", comp)
  edgeR_FDR_col <- paste0("FDR_edgeR_", comp)
  
  ##########################################################
  ## DESeq2 columns
  ##########################################################
  
  DESeq2_logFC_col <- paste0("log2FoldChange_DESeq2_", comp)
  DESeq2_FDR_col <- paste0("padj_DESeq2_", comp)
  
  ##########################################################
  ## Status columns
  ##########################################################
  
  edgeR_status_col <- paste0("Status_edgeR_", comp)
  
  DESeq2_status_col <- paste0("Status_DESeq2_", comp)
  
  ##########################################################
  ## Add edgeR status
  ##########################################################
  
  master_df[[edgeR_status_col]] <- assign_status(
    master_df[[edgeR_logFC_col]],
    master_df[[edgeR_FDR_col]]
  )
  
  ##########################################################
  ## Add DESeq2 status
  ##########################################################
  
  master_df[[DESeq2_status_col]] <- assign_status(
    master_df[[DESeq2_logFC_col]],
    master_df[[DESeq2_FDR_col]]
  )
  
  ##########################################################
  ## Corroboration columns
  ##########################################################
  
  corroborated_col <- paste0("Corroborated_", comp)
  
  concordant_col <- paste0("Direction_Concordant_", comp)
  
  evidence_col <- paste0("Evidence_Tier_", comp)
  
  ##########################################################
  ## Corroborated?
  ##########################################################
  
  master_df[[corroborated_col]] <- ifelse(
    master_df[[edgeR_status_col]] != "Not_Sig" &
      master_df[[DESeq2_status_col]] != "Not_Sig",
    "YES",
    "NO"
  )
  
  ##########################################################
  ## Direction concordance
  ##########################################################
  
  master_df[[concordant_col]] <- ifelse(
    master_df[[edgeR_status_col]] ==
      master_df[[DESeq2_status_col]] &
      master_df[[edgeR_status_col]] != "Not_Sig",
    "YES",
    "NO"
  )
  
  ##########################################################
  ## Evidence tiers
  ##########################################################
  
  master_df[[evidence_col]] <- case_when(
    
    master_df[[edgeR_status_col]] != "Not_Sig" &
      master_df[[DESeq2_status_col]] != "Not_Sig" &
      master_df[[edgeR_status_col]] ==
      master_df[[DESeq2_status_col]] ~
      "HIGH",
    
    xor(
      master_df[[edgeR_status_col]] != "Not_Sig",
      master_df[[DESeq2_status_col]] != "Not_Sig"
    ) ~
      "MODERATE",
    
    master_df[[edgeR_status_col]] != "Not_Sig" &
      master_df[[DESeq2_status_col]] != "Not_Sig" &
      master_df[[edgeR_status_col]] !=
      master_df[[DESeq2_status_col]] ~
      "LOW",
    
    TRUE ~ "NONE"
  )
}

############################################################
############################################################
## OVERALL SUMMARY COLUMNS
############################################################
############################################################

############################################################
## Significant in any comparison?
############################################################

corroborated_columns <- grep(
  "^Corroborated_",
  colnames(master_df),
  value = TRUE
)

master_df$Corroborated_Any_Comparison <- ifelse(
  rowSums(master_df[, corroborated_columns] == "YES",
          na.rm = TRUE) > 0,
  "YES",
  "NO"
)

############################################################
## Any significant result in any method?
############################################################

status_columns <- grep(
  "^Status_",
  colnames(master_df),
  value = TRUE
)

master_df$Significant_Any_Method <- ifelse(
  rowSums(master_df[, status_columns] != "Not_Sig",
          na.rm = TRUE) > 0,
  "YES",
  "NO"
)

############################################################
## Count corroborated comparisons
############################################################

master_df$n_Corroborated_Comparisons <- rowSums(
  master_df[, corroborated_columns] == "YES",
  na.rm = TRUE
)

############################################################
############################################################
## CREATE FILTERED DATASETS
############################################################
############################################################

############################################################
## High confidence genes
############################################################

high_confidence_df <- master_df %>%
  filter(Corroborated_Any_Comparison == "YES")

############################################################
## Any significant genes
############################################################

significant_any_df <- master_df %>%
  filter(Significant_Any_Method == "YES")

############################################################
## Discordant genes
############################################################

discordant_columns <- grep(
  "^Direction_Concordant_",
  colnames(master_df),
  value = TRUE
)

discordant_df <- master_df %>%
  filter(
    rowSums(
      master_df[, discordant_columns] == "NO",
      na.rm = TRUE
    ) > 0
  )

############################################################
############################################################
## REORDER IMPORTANT COLUMNS
############################################################
############################################################

priority_columns <- c(
  "geneID",
  "Significant_Any_Method",
  "Corroborated_Any_Comparison",
  "n_Corroborated_Comparisons"
)

remaining_columns <- setdiff(
  colnames(master_df),
  priority_columns
)

master_df <- master_df %>%
  select(all_of(priority_columns), everything())

############################################################
############################################################
## WRITE OUTPUTS
############################################################
############################################################

write.table(
  master_df,
  file = "MASTER_DEG_TABLE/BSUD_MASTER_DEG_TABLE_ALL_GENES.tab",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

write_xlsx(
  master_df,
  path = "MASTER_DEG_TABLE/BSUD_MASTER_DEG_TABLE_ALL_GENES.xlsx"
)

############################################################
## High confidence genes
############################################################

write.table(
  high_confidence_df,
  file = "MASTER_DEG_TABLE/BSUD_MASTER_DEG_TABLE_HIGH_CONFIDENCE.tab",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

write_xlsx(
  high_confidence_df,
  path = "MASTER_DEG_TABLE/BSUD_MASTER_DEG_TABLE_HIGH_CONFIDENCE.xlsx"
)

############################################################
## Any significant genes
############################################################

write.table(
  significant_any_df,
  file = "MASTER_DEG_TABLE/BSUD_MASTER_DEG_TABLE_SIGNIFICANT_ANY.tab",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

write_xlsx(
  significant_any_df,
  path = "MASTER_DEG_TABLE/BSUD_MASTER_DEG_TABLE_SIGNIFICANT_ANY.xlsx"
)

############################################################
## Discordant genes
############################################################

write.table(
  discordant_df,
  file = "MASTER_DEG_TABLE/BSUD_MASTER_DEG_TABLE_DISCORDANT.tab",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

write_xlsx(
  discordant_df,
  path = "MASTER_DEG_TABLE/BSUD_MASTER_DEG_TABLE_DISCORDANT.xlsx"
)

############################################################
############################################################
## SUMMARY STATISTICS
############################################################
############################################################

summary_stats <- data.frame(
  
  Metric = c(
    "Total genes",
    "Genes significant in any method",
    "Genes corroborated in >=1 comparison",
    "Discordant genes"
  ),
  
  Count = c(
    nrow(master_df),
    nrow(significant_any_df),
    nrow(high_confidence_df),
    nrow(discordant_df)
  )
)

write.table(
  summary_stats,
  file = "MASTER_DEG_TABLE/MASTER_DEG_TABLE_summary_statistics.tab",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

