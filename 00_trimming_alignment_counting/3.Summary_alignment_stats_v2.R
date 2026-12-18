########################################### HISAT2_Parasite alignment stats ###########################################

setwd("/Users/tpennance/Documents/Documents - OCN-RES829-MBP/tpennanceWU/PostDoc/RESEARCH_PROPOSALS/Transcriptomics/data/alignment_stats/HISAT2_Parasite")

# List all files with the .Stats.txt extension in the directory
file_list <- list.files(pattern = "\\.stats\\.txt$")

# Create an empty data frame to store the results
result_df <- data.frame()

# Loop through each file and read the data
for (file in file_list) {
  # Read the file
  data <- readLines(file, warn = FALSE)
  
  # Extract the numeric values from lines
  numeric_values <- numeric(length = 13)
  lines_to_extract <- c(1, 2, 3, 4, 5, 7, 8, 10, 11, 12, 13, 14, 15)
  for (i in lines_to_extract) {
    line <- data[i]
    numeric_value <- as.numeric(regmatches(line, regexpr("[0-9.]+", line)))
    if (length(numeric_value) > 0) {
      numeric_values[i] <- numeric_value[1]
    }
  }
  
  # Create a data frame with the extracted information
  file_info <- data.frame(
    SAMPLE = file,
    Reads = numeric_values[1],
    PairedReads = numeric_values[2],
    AlignedConcordantly0 = numeric_values[3],
    AlignedConcordantly1 = numeric_values[4],
    AlignedConcordantlyGT1 = numeric_values[5],
    PairsAligned0 = numeric_values[7],
    AlignedDiscordantly1 = numeric_values[8],
    PairsAligned0OrDiscordant = numeric_values[10],
    MatesMakeUpPairs = numeric_values[11],
    MatesAligned0 = numeric_values[12],
    MatesAligned1 = numeric_values[13],
    MatesAlignedGT1 = numeric_values[14],
    OverallAlignmentRate = numeric_values[15]
  )
  
  # Append the data to the result_df
  result_df <- rbind(result_df, file_info)
}

# Change column names
column_names <- colnames(result_df)

# Append '_HISAT2_Parasite' to all column names except the first one
for (col_index in 2:length(column_names)) {
  column_names[col_index] <- paste0(column_names[col_index], '_HISAT2_Parasite')
}

# Update the column names of the dataframe
colnames(result_df) <- column_names

# clean up
rm(file_info, col_index, column_names, data, file_list, file,i, line, lines_to_extract, numeric_values, numeric_value)

########################################### HISAT2_Snail alignment stats ###########################################


setwd("/Users/tpennance/Documents/Documents - OCN-RES829-MBP/tpennanceWU/PostDoc/RESEARCH_PROPOSALS/Transcriptomics/data/alignment_stats/HISAT2_Snail")

# List all files with the .Stats.txt extension in the directory
file_list <- list.files(pattern = "\\.stats\\.txt$")

# Create an empty data frame to store the results
result_df3 <- data.frame()

# Loop through each file and read the data
for (file in file_list) {
  # Read the file
  data <- readLines(file, warn = FALSE)
  
  # Extract the numeric values from lines
  numeric_values <- numeric(length = 13)
  lines_to_extract <- c(1, 2, 3, 4, 5, 7, 8, 10, 11, 12, 13, 14, 15)
  for (i in lines_to_extract) {
    line <- data[i]
    numeric_value <- as.numeric(regmatches(line, regexpr("[0-9.]+", line)))
    if (length(numeric_value) > 0) {
      numeric_values[i] <- numeric_value[1]
    }
  }
  
  # Create a data frame with the extracted information
  file_info <- data.frame(
    SAMPLE = file,
    Reads = numeric_values[1],
    PairedReads = numeric_values[2],
    AlignedConcordantly0 = numeric_values[3],
    AlignedConcordantly1 = numeric_values[4],
    AlignedConcordantlyGT1 = numeric_values[5],
    PairsAligned0 = numeric_values[7],
    AlignedDiscordantly1 = numeric_values[8],
    PairsAligned0OrDiscordant = numeric_values[10],
    MatesMakeUpPairs = numeric_values[11],
    MatesAligned0 = numeric_values[12],
    MatesAligned1 = numeric_values[13],
    MatesAlignedGT1 = numeric_values[14],
    OverallAlignmentRate = numeric_values[15]
  )
  
  # Append the data to the result_df3
  result_df3 <- rbind(result_df3, file_info)
}

# Change column names
column_names <- colnames(result_df3)

# Append '_HISAT2_Snail' to all column names except the first one
for (col_index in 2:length(column_names)) {
  column_names[col_index] <- paste0(column_names[col_index], '_HISAT2_Snail')
}

# Update the column names of the dataframe
colnames(result_df3) <- column_names

# Print or further process the modified dataframe
print(result_df3)

# clean up
rm(file_info, col_index, column_names, data, file_list, file,i, line, lines_to_extract, numeric_values, numeric_value)

###### Merge_Dataframes #####

library(dplyr)

# change sample ID for merge
result_df <- result_df %>%
  mutate(SAMPLE = sub("_Sm_alignment\\.stats\\.txt$", "", SAMPLE))

result_df3 <- result_df3 %>%
  mutate(SAMPLE = sub("_alignment\\.stats\\.txt$", "", SAMPLE))

temp_merge_result_df <- full_join(as.data.frame(result_df), as.data.frame(result_df3), by = 'SAMPLE')

#clean up
rm(result_df, result_df3)

###### merge with htseq-count datasets ###### 
library(readr)

# load Sman htseq-count data
htseq_count_sman <- read_tsv("/Users/tpennance/Documents/Documents - OCN-RES829-MBP/tpennanceWU/PostDoc/RESEARCH_PROPOSALS/Transcriptomics/data/Counts_Smansoni_v10_RF/HTSeq_count_summary.tsv")

# Change column names
names(htseq_count_sman)[names(htseq_count_sman) == "Sample"] <- "SAMPLE"
column_names <- colnames(htseq_count_sman)
# Append '_htseq-count_Parasite' to all column names except the first one
for (col_index in 2:length(column_names)) {
  column_names[col_index] <- paste0(column_names[col_index], '_htseq-count_Parasite')
}
# Update the column names of the dataframe
colnames(htseq_count_sman) <- column_names
# change sample ID for merge
htseq_count_sman <- htseq_count_sman %>%
  mutate(SAMPLE = sub("_Sm", "", SAMPLE))

# clean up
rm(col_index, column_names)


# load bsud htseq-count data
htseq_count_bsud <- read_tsv("/Users/tpennance/Documents/Documents - OCN-RES829-MBP/tpennanceWU/PostDoc/RESEARCH_PROPOSALS/Transcriptomics/data/Counts_Bsud_RF/HTSeq_count_summary.tsv")

# Change column names
names(htseq_count_bsud)[names(htseq_count_bsud) == "Sample"] <- "SAMPLE"
column_names <- colnames(htseq_count_bsud)
# Append '_htseq-count_Parasite' to all column names except the first one
for (col_index in 2:length(column_names)) {
  column_names[col_index] <- paste0(column_names[col_index], '_htseq-count_Snail')
}
# Update the column names of the dataframe
colnames(htseq_count_bsud) <- column_names

# clean up
rm(col_index, column_names)


# merge with Novogene QC data / treatment / groups data
library(readxl)
novogene_data <- read_xlsx("/Users/tpennance/Documents/Documents - OCN-RES829-MBP/tpennanceWU/PostDoc/RESEARCH_PROPOSALS/Transcriptomics/data/Transcriptomics_samples_Novogene_data.xlsx")

# merge data
temp_merge_result_df2 <- full_join(as.data.frame(temp_merge_result_df), as.data.frame(htseq_count_sman), by = 'SAMPLE')
temp_merge_result_df3 <- full_join(as.data.frame(temp_merge_result_df2), as.data.frame(htseq_count_bsud), by = 'SAMPLE')
Transcriptomics_alignment_stats <- full_join(as.data.frame(novogene_data), as.data.frame(temp_merge_result_df3), by = 'SAMPLE')

rm(htseq_count_bsud, htseq_count_sman, temp_merge_result_df2, temp_merge_result_df, temp_merge_result_df3, novogene_data)

##### Generate Table #####

setwd("/Users/tpennance/Documents/Documents - OCN-RES829-MBP/tpennanceWU/R_folder/mRNA/mRNA_analysis_v2026/")
# make folder for alignment_count_stats
if (!dir.exists("alignment_count_stats")) {
  dir.create("alignment_count_stats")
  message("Directory 'alignment_count_stats' created.")
} else {
  message("Directory 'alignment_count_stats' already exists.")
}
write.table(Transcriptomics_alignment_stats, file= "alignment_count_stats/transcriptomics_alignment_stats.tab", sep = "\t", col.names = NA)
library(writexl)
write_xlsx(Transcriptomics_alignment_stats, path = "alignment_count_stats/transcriptomics_alignment_stats.xlsx")



#### PLOT Sm READS PER SAMPLE ####

# make folder for parasite_transcript_analysis
if (!dir.exists("parasite_transcript_analysis")) {
  dir.create("parasite_transcript_analysis")
  message("Directory 'parasite_transcript_analysis' created.")
} else {
  message("Directory 'parasite_transcript_analysis' already exists.")
}

#Transcriptomics_alignment_stats <- read_tsv("/Users/tpennance/Documents/Documents - OCN-RES829-MBP/tpennanceWU/R_folder/mRNA/mRNA_analysis_v2026/alignment_count_stats/transcriptomics_alignment_stats.tab")
Transcriptomics_alignment_stats <- Transcriptomics_alignment_stats %>%
  mutate(
    Treatment_Time = factor(
      interaction(Treatment, Time),
      levels = c("Control.8", "UNMKENYA.8", "NMRI.8", 
                 "Control.24", "UNMKENYA.24", "NMRI.24", 
                 "Control.72", "UNMKENYA.72", "NMRI.72")
    ),
    SAMPLE = factor(SAMPLE, levels = SAMPLE[order(Treatment_Time)])
  )
library(ggplot2)
# Plot with the reordered SAMPLE factor
pdf('parasite_transcript_analysis/Sm_Read_count_per_sample.pdf', width=20, height=10, useDingbats=FALSE)
p <- ggplot(Transcriptomics_alignment_stats, aes(x = SAMPLE, y = Assigned_to_genes_htseq-count_Parasite, fill = Treatment)) +
  geom_bar(stat = "identity") +
  labs(x = "Sample ID", y = "Total Read Counts", fill = "Treatment-Time") +
  theme_minimal() +
  ylim(0,2500) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
  scale_fill_manual(values = c("Control" = "black", "NMRI" = "red", "UNMKENYA" = "lightgreen"))  # Set custom colors
print(p)
dev.off()

