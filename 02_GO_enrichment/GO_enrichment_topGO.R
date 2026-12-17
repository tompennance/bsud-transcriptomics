#!/usr/bin/env Rscript
# Gene Ontology enrichment of the lists of differentially expressed genes (topGO, weight01 algorithm, Fisher's
# exact test).
#
# Each list of up- or downregulated genes is tested against the tested genes that carry at least one GO term
# (genes that passed the expression filter of the differential expression analysis). Terms with p <= 0.05 are
# written out for each list and ontology.
#
# Usage
#   Rscript GO_enrichment_topGO.R <gene_list_folder> <GO_annotation.tsv[.gz]> <output_folder> [nodeSize] [p_cutoff]
#
# Inputs
#   gene_list_folder   one text file per list, one gene ID per line, named <list>.txt
#                      (written by make_gene_lists.py)
#   GO_annotation      two tab-separated columns without header: gene ID, comma-separated GO terms (may be empty).
#                      One row per tested gene with a functional annotation. GO terms are those assigned by
#                      eggNOG-mapper, with the terms of the 336 genes listed in GO_terms_removed.csv left out.
#   nodeSize           terms with fewer annotated genes are not tested (default 10)
#   p_cutoff           default 0.05
#
# Outputs
#   <output_folder>/<list>_<BP|MF|CC>.tsv   GO.ID, Term, Annotated, Significant, Expected, P_Value, FDR
#   <output_folder>/annotation_coverage.csv number of genes of each list that carry a GO term
#   <output_folder>/sessionInfo.txt
#
# Requires R with topGO (Bioconductor). The results in the manuscript were obtained with topGO 2.64.0 and GO.db 3.23.1 (R 4.6.1).

suppressPackageStartupMessages(library(topGO))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("usage: GO_enrichment_topGO.R gene_list_folder GO_annotation.tsv output_folder [nodeSize] [p_cutoff]")
list_dir <- args[1]; annot_file <- args[2]; out_dir <- args[3]
NODESIZE <- if (length(args) >= 4) as.integer(args[4]) else 10L
PCUT     <- if (length(args) >= 5) as.numeric(args[5]) else 0.05
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

annot <- readMappings(annot_file)          # gene -> GO terms
universe <- names(annot)
message(sprintf("%d genes in the annotation file, %d with at least one GO term",
                length(universe), sum(lengths(annot) > 0)))

run_go <- function(query, ontology) {
  gl <- factor(as.integer(universe %in% query), levels = c(0, 1)); names(gl) <- universe
  if (sum(gl == 1) < 3) return(NULL)
  dat <- suppressMessages(new("topGOdata", ontology = ontology, allGenes = gl, nodeSize = NODESIZE,
                              annot = annFUN.gene2GO, gene2GO = annot))
  res <- suppressMessages(runTest(dat, statistic = "fisher", algorithm = "weight01"))
  tab <- GenTable(dat, P_Value = res, orderBy = "P_Value", topNodes = length(score(res)), numChar = 200)
  p <- suppressWarnings(as.numeric(sub("^<\\s*", "", tab$P_Value)))     # GenTable prints "< 1e-30" for the smallest values
  p[is.na(p)] <- .Machine$double.xmin
  tab$P_Value <- p
  tab$FDR <- p.adjust(p, method = "BH")
  tab
}

files <- list.files(list_dir, pattern = "\\.txt$")
if (length(files) == 0) stop("no <list>.txt files in ", list_dir)
coverage <- list()
for (f in files) {
  name <- sub("\\.txt$", "", f)
  query <- unique(readLines(file.path(list_dir, f))); query <- query[nzchar(query)]
  with_go <- sum(query %in% universe[lengths(annot) > 0])
  coverage[[name]] <- data.frame(list = name, genes = length(query), genes_with_GO_term = with_go)
  message(sprintf("%-28s %5d genes, %5d with a GO term", name, length(query), with_go))
  for (ont in c("BP", "MF", "CC")) {
    tab <- run_go(query, ont)
    if (is.null(tab)) next
    write.table(tab[tab$P_Value <= PCUT, ], file.path(out_dir, sprintf("%s_%s.tsv", name, ont)),
                sep = "\t", quote = FALSE, row.names = FALSE)
  }
}
write.csv(do.call(rbind, coverage), file.path(out_dir, "annotation_coverage.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
