## Annotate DE genes version 3 ## 
## This script developed to create a more comprehensive dataset for the significantly DE genes, including:

setwd("/Users/tpennance/Documents/Documents - OCN-RES829-MBP/tpennanceWU/R_folder/mRNA/mRNA_analysis_v2026/")

library(tidyverse)
library(stringr)
library(dplyr)
library(readr)

high_confidence_df <- read.table("MASTER_DEG_TABLE/BSUD_MASTER_DEG_TABLE_HIGH_CONFIDENCE.tab", header = TRUE)



#### Annotation data and description data to merge with ####
# Load gene coordinates
gene_coords <- read.csv("Bsudanica_gene_coordinates.csv")

# New TMR table created by Javier 4-8-2024, listing TMRs and regions for largest isofrom
New_TMR_Table <- read.csv("/Users/tpennance/Library/CloudStorage/OneDrive-NaturalHistoryMuseum/TomPennance_SharePoint_Documents/tpennanceWU/Biom_sud_annotation/TMHMM/New_TMR_Table.csv")
names(New_TMR_Table)[names(New_TMR_Table) == "Gen"] <- "geneID"
New_TMR_Table <- New_TMR_Table[, 1:8]

# Pennance et al. 2024 Supp Table 2 Key Gene orthologs (immune related genes)
KeyGenes <- read.csv("/Users/tpennance/Documents/Documents - OCN-RES829-MBP/tpennanceWU/R_folder/mRNA/mRNA_analysis_v2026/Supp_Table_2_Key_genes.csv", header = TRUE)
names(KeyGenes)[names(KeyGenes) == "Biomphalaria.sudanica.gene"] <- "geneID"
KeyGenes <- KeyGenes[, c(1, 7)]
KeyGenes[, 1] <- gsub("\\s*\\([^\\)]+\\)", "", KeyGenes[, 1])
names(KeyGenes)[names(KeyGenes) == "Candidate.gene...genomic.region..and.study.ies..where.first.identified..DOI."] <- "CandidateGene"

# BB02 orthologs
Bsud_BB02_orthologs <- read.table("/Users/tpennance/Documents/Documents - OCN-RES829-MBP/tpennanceWU/PostDoc/RESEARCH_PROPOSALS/Transcriptomics/analysis/orthologs/Bsud_BB02_orthologs_v2.txt", header = TRUE)
# remove isoform information from BGLB protein ID's
Bsud_BB02_orthologs$GeneA_part <- str_extract(Bsud_BB02_orthologs$GeneA, "^[^-]+")
names(Bsud_BB02_orthologs)[names(Bsud_BB02_orthologs) == "GeneB"] <- "geneID"
names(Bsud_BB02_orthologs)[names(Bsud_BB02_orthologs) == "GeneA_part"] <- "BglabBB02_geneID"
names(Bsud_BB02_orthologs)[names(Bsud_BB02_orthologs) == "GeneA"] <- "BglabBB02_isoformID"

# Bp505 orthologs
Bsud_Bp505_orthologs <- read.table("/Users/tpennance/Documents/Documents - OCN-RES829-MBP/tpennanceWU/PostDoc/RESEARCH_PROPOSALS/Transcriptomics/analysis/orthologs/Bsud_Bp505_orthologs_v2.txt", header = TRUE)
# remove isoform information from BGLB protein ID's
Bsud_Bp505_orthologs$GeneA_part <- str_extract(Bsud_Bp505_orthologs$GeneA, "^[^-]+")
names(Bsud_Bp505_orthologs)[names(Bsud_Bp505_orthologs) == "GeneB"] <- "geneID"
names(Bsud_Bp505_orthologs)[names(Bsud_Bp505_orthologs) == "GeneA_part"] <- "Bp505_geneID"
names(Bsud_Bp505_orthologs)[names(Bsud_Bp505_orthologs) == "GeneA"] <- "Bp505_isoformID"

# Pennance et al. 2024 Supp Table 8 Location signals, Transmembrane domains, InterPro signals
LocationSignals <- read.csv("/Users/tpennance/Documents/Documents - OCN-RES829-MBP/tpennanceWU/R_folder/mRNA/mRNA_analysis_v2026/Supp_Table_8_Location_Signals.csv", header =TRUE)
# remove isoform infomration and duplicated entries
LocationSignals$ProtID <- sub("\\.(\\d+)\\..*", ".\\1", LocationSignals$ProtID)
LocationSignals <- LocationSignals %>%
  mutate(ProtID = sub("\\.(\\d+)\\..*", ".\\1", ProtID)) %>%  # Extract numeric part
  distinct(ProtID, .keep_all = TRUE)  # Remove duplicated rows based on ProtID
names(LocationSignals)[names(LocationSignals) == "ProtID"] <- "geneID"
LocationSignals <- LocationSignals[, c(1, 2)]
names(LocationSignals)[names(LocationSignals) == "Type"] <- "LocationSignals_Type"


# Pennance et al. 2024 Supp Table 14 CREPs/FREPs
FREPsCREPs <- read.csv("/Users/tpennance/Documents/Documents - OCN-RES829-MBP/tpennanceWU/R_folder/mRNA/mRNA_analysis_v2026/Supp_Table_14_Bsud_CREP_FREP_Summary.csv", header = TRUE)
FREPsCREPs$ProtID <- sub("\\.(\\d+)\\..*", ".\\1", FREPsCREPs$ProtID)
names(FREPsCREPs)[names(FREPsCREPs) == "ProtID"] <- "geneID"
FREPsCREPs <- FREPsCREPs[, c(1, 3)]

# Pennance et al. 2024 Supp Table 17 Hyperdiverse genes
DiverseGenes <- read.csv("/Users/tpennance/Documents/Documents - OCN-RES829-MBP/tpennanceWU/R_folder/mRNA/mRNA_analysis_v2026/Supp_Table_17_Hyperdiverse_genes.csv", header = TRUE)
DiverseGenes <- DiverseGenes[, c(1, 9, 10, 12, 13, 14, 32)]

# Lu et al. 2022 Table S3. Expression summary of the previous genome wide mapping studies (GWMS) and other 6 feature-specific studies 
LuTabS3 <- read.csv("/Users/tpennance/Documents/Documents - OCN-RES829-MBP/tpennanceWU/R_folder/mRNA/mRNA_analysis_v2026/Lu-2022-Table_S3.csv", header = TRUE)
names(LuTabS3)[names(LuTabS3) == "VB.ID"] <- "BglabBB02_geneID"

# Linkage groups from B. sudanica
LGsBsud <- read.table("/Users/tpennance/Library/CloudStorage/OneDrive-NaturalHistoryMuseum/TomPennance_SharePoint_Documents/tpennanceWU/Biom_sud_annotation/Linkage_maps/Bsud111_ccs_assembly_contig_lengths_Bu_ordered_tweaked.txt", header = TRUE, sep = "\t")
LGsBsud <- LGsBsud[, c(1,4)]

#### Interpro data ####
Supp_File_3_Interpro <- read_xlsx("Supp_File_3_Interpro.xlsx")

# Step 1: Rename "Protein_ID" to "geneID"
Supp_File_3_Interpro <- Supp_File_3_Interpro %>%
  dplyr::rename(geneID = Protein_ID)

# Step 2: Remove everything after the second '.' in "geneID"
Supp_File_3_Interpro <- Supp_File_3_Interpro %>%
  dplyr::mutate(geneID = str_replace(geneID, "^([^.]+\\.[^.]+)\\..*", "\\1"))

# Step 3: Filter rows with non-missing InterPro_Accession and create Supp_File_3_Interpro_2
Supp_File_3_Interpro_2 <- Supp_File_3_Interpro %>%
  filter(
    !is.na(InterPro_Accession) &
      geneID != "-" &
      InterPro_Accession != "-" &
      InterPro_Accession_description != "-"
  ) %>%
  dplyr::select(geneID, InterPro_Accession, InterPro_Accession_description)

# Step 4: Concatenate unique InterPro_Accession and InterPro_Accession_description per geneID
Supp_File_3_Interpro_2 <- Supp_File_3_Interpro_2 %>%
  group_by(geneID) %>%
  summarise(
    InterPro_Accession = paste(unique(InterPro_Accession), collapse = ","),
    InterPro_Accession_description = paste(unique(InterPro_Accession_description), collapse = ";")
  ) %>%
  ungroup()

rm(Supp_File_3_Interpro)


### MERGE DATA ####

# Merge dataframes
temp_merge_result_df <- merge(high_confidence_df, LocationSignals, by = "geneID", all.x = TRUE)
temp_merge_result_df <- merge(temp_merge_result_df, New_TMR_Table, by = "geneID", all.x = TRUE)
temp_merge_result_df <- merge(temp_merge_result_df, KeyGenes, by = "geneID", all.x = TRUE)
temp_merge_result_df <- merge(temp_merge_result_df, Bsud_BB02_orthologs, by = "geneID", all.x = TRUE)
temp_merge_result_df <- merge(temp_merge_result_df, Bsud_Bp505_orthologs, by = "geneID", all.x = TRUE)
temp_merge_result_df <- merge(temp_merge_result_df, FREPsCREPs, by = "geneID", all.x = TRUE)
temp_merge_result_df <- merge(temp_merge_result_df, DiverseGenes, by = "geneID", all.x = TRUE)
temp_merge_result_df <- merge(temp_merge_result_df, LuTabS3, by = "BglabBB02_geneID", all.x = TRUE)
temp_merge_result_df <- merge(temp_merge_result_df, gene_coords, by = "geneID", all.x = TRUE)
temp_merge_result_df <- merge(temp_merge_result_df, LGsBsud, by = "Contig", all.x = TRUE)
temp_merge_result_df <- merge(temp_merge_result_df, Supp_File_3_Interpro_2, by = "geneID", all.x = TRUE)


#### CHECK: Remove columns that are not significant DE genes for CvsN or CvsK (shouldn't be any) ####
# Subset the dataframe to keep rows where at least one of the specified columns has a value less than 0.05
# check colnames
colnames(temp_merge_result_df)[startsWith(colnames(temp_merge_result_df), "FDR")]
temp_merge_result_df <- temp_merge_result_df[rowSums(temp_merge_result_df[, c("FDR_edgeR_C8vsK8", "FDR_edgeR_C8vsN8", "FDR_edgeR_C24vsK24", "FDR_edgeR_C24vsN24", "FDR_edgeR_C72vsK72", "FDR_edgeR_C72vsK72Sm", "FDR_edgeR_C72vsN72")] < 0.05, na.rm = TRUE) > 0, ]
# should stay the same size in our data.



# Move the new columns to the first positions
temp_merge_result_df <- dplyr::select(temp_merge_result_df, geneID, Contig, LG, Start, End, Length_aa, N_TMRs, 
                                      Status_edgeR_C8vsK8, Status_DESeq2_C8vsK8, Status_edgeR_C8vsN8, Status_DESeq2_C8vsN8, 
                                      Status_edgeR_C24vsK24, Status_DESeq2_C24vsK24, Status_edgeR_C24vsN24, Status_DESeq2_C24vsN24,
                                      Status_edgeR_C72vsK72, Status_DESeq2_C72vsK72, Status_edgeR_C72vsK72Sm, Status_DESeq2_C72vsK72Sm, Status_edgeR_C72vsN72, Status_DESeq2_C72vsN72,
                                      everything())

write.table(temp_merge_result_df, file = "MASTER_DEG_TABLE/BSUD_MASTER_DEG_TABLE_HIGH_CONFIDENCE.annotated.tab", sep = "\t", col.names = TRUE, row.names = FALSE)
write_xlsx(temp_merge_result_df, path = "MASTER_DEG_TABLE/BSUD_MASTER_DEG_TABLE_HIGH_CONFIDENCE.annotated.xlsx")
