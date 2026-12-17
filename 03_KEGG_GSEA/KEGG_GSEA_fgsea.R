#!/usr/bin/env Rscript
# KEGG pathway gene set enrichment analysis (fgsea, multilevel method) for the seven comparisons of exposed snails
# with controls.
#
# Genes are ranked by sign(log2 fold change) x -log10(p) from edgeR (written by
# 01_differential_expression/make_gene_lists.py). Only genes assigned to at least one KEGG pathway enter the
# ranked list. Gene sets of 10 to 500 genes are tested; p-values are adjusted across pathways within a comparison
# (Benjamini-Hochberg).
#
# Usage
#   Rscript KEGG_GSEA_fgsea.R <ranked_list_folder> <KEGG_pathway_to_gene.csv> <KEGG_pathway_names.tsv> <output_folder>
#
# Inputs
#   ranked_list_folder        <comparison>.rnk, two tab-separated columns without header: gene ID, statistic
#   KEGG_pathway_to_gene.csv  columns term (KEGG pathway, ko identifier) and gene
#   KEGG_pathway_names.tsv    columns KEGG_ID, Pathway, KEGG_category
#
# Output
#   <output_folder>/<comparison>_KEGG_GSEA.csv   ID, Description, setSize, enrichmentScore, NES, pvalue, p.adjust,
#                                                log2err, core_enrichment (leading-edge genes, slash-separated)
#   <output_folder>/sessionInfo.txt
#
# Requires R with fgsea (Bioconductor). The results in the manuscript were obtained with fgsea 1.38.0 (R 4.6.1).
# fgsea estimates p-values by sampling, so p-values differ slightly between fgsea versions.

suppressPackageStartupMessages(library(fgsea))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) stop("usage: KEGG_GSEA_fgsea.R ranked_list_folder KEGG_pathway_to_gene.csv KEGG_pathway_names.tsv output_folder")
rank_dir <- args[1]; sets_file <- args[2]; names_file <- args[3]; out_dir <- args[4]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
MIN_SIZE <- 10; MAX_SIZE <- 500; SEED <- 42

t2g <- read.csv(sets_file, stringsAsFactors = FALSE); colnames(t2g) <- c("term", "gene")
annotated <- unique(t2g$gene); sets <- split(t2g$gene, t2g$term)
nm <- read.delim(names_file, stringsAsFactors = FALSE, quote = "")
name_of <- setNames(nm$Pathway, nm$KEGG_ID)

for (f in list.files(rank_dir, pattern = "\\.rnk$")) {
  cmp <- sub("\\.rnk$", "", f)
  df <- read.table(file.path(rank_dir, f), sep = "\t", col.names = c("id", "stat"), stringsAsFactors = FALSE)
  gl <- sort(setNames(df$stat, df$id), decreasing = TRUE)
  gl <- gl[names(gl) %in% annotated]                      # genes assigned to a KEGG pathway
  set.seed(SEED)
  r <- suppressWarnings(fgseaMultilevel(pathways = sets, stats = gl, minSize = MIN_SIZE, maxSize = MAX_SIZE, eps = 0,
                                        nPermSimple = 1000, gseaParam = 1,
                                        BPPARAM = BiocParallel::SerialParam(progressbar = FALSE)))
  r <- as.data.frame(r); r <- r[order(r$pval), ]
  d <- data.frame(ID = r$pathway,
                  Description = ifelse(is.na(name_of[r$pathway]), r$pathway, name_of[r$pathway]),
                  setSize = r$size, enrichmentScore = r$ES, NES = r$NES, pvalue = r$pval,
                  p.adjust = p.adjust(r$pval, "BH"), log2err = r$log2err,
                  core_enrichment = sapply(r$leadingEdge, paste, collapse = "/"), stringsAsFactors = FALSE)
  write.csv(d, file.path(out_dir, paste0(cmp, "_KEGG_GSEA.csv")), row.names = FALSE)
  cat(sprintf("%-10s ranked genes with a KEGG pathway %d | pathways tested %d | adjusted p < 0.05: %d\n",
              cmp, length(gl), nrow(d), sum(d$p.adjust < 0.05)))
}
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
