# Add GO terms to annotation file

library(tidyverse)
library(writexl)

############################################################
## 1. Read Full_Genome.tab
############################################################

full_genome_path <- "/Users/tpennance/Documents/Documents - OCN-RES829-MBP/tpennanceWU/R_folder/mRNA/mRNA_analysis_v2026/Full_Genome.tab"

# Read lines manually so genes with no GO terms are retained
full_genome_GO <- readLines(full_genome_path) %>%
  str_split_fixed(pattern = "\t", n = 2) %>%
  as.data.frame(stringsAsFactors = FALSE)

colnames(full_genome_GO) <- c("geneID", "GO_IDs")

# Convert blank GO entries to NA
full_genome_GO <- full_genome_GO %>%
  mutate(
    geneID = str_trim(geneID),
    GO_IDs = na_if(str_trim(GO_IDs), "")
  )


############################################################
## 2. Read master DEG table
############################################################

master_DEG <- read.delim(
  "/Users/tpennance/Documents/Documents - OCN-RES829-MBP/tpennanceWU/R_folder/mRNA/mRNA_analysis_v2026/MASTER_DEG_TABLE/BSUD_MASTER_DEG_TABLE_HIGH_CONFIDENCE.annotated.tab",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

############################################################
## 3. Add GO annotations
############################################################

master_DEG_with_GO <- master_DEG %>%
  left_join(full_genome_GO, by = "geneID")

write.table(master_DEG_with_GO, file = "/Users/tpennance/Documents/Documents - OCN-RES829-MBP/tpennanceWU/R_folder/mRNA/mRNA_analysis_v2026/MASTER_DEG_TABLE/BSUD_MASTER_DEG_TABLE_HIGH_CONFIDENCE.annotated.GO.tab", sep = "\t", col.names = TRUE, row.names = FALSE)
write_xlsx(master_DEG_with_GO, path = "/Users/tpennance/Documents/Documents - OCN-RES829-MBP/tpennanceWU/R_folder/mRNA/mRNA_analysis_v2026/MASTER_DEG_TABLE/BSUD_MASTER_DEG_TABLE_HIGH_CONFIDENCE.annotated.GO.xlsx")
