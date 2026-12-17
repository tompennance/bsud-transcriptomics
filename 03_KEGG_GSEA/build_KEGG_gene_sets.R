#!/usr/bin/env Rscript
# KEGG Orthology (KO) identifiers and KEGG pathway gene sets for Biomphalaria sudanica genes.
#
# KO identifiers come from two sources, which are combined:
#   1. GhostKOALA (the B. sudanica proteome submitted to www.kegg.jp/ghostkoala; its "user_ko" output);
#   2. the KO of the B. glabrata ortholog, for genes whose ortholog is annotated in KEGG (organism code bgt).
#      KEGG identifies B. glabrata genes by NCBI GeneID. The GeneID is read from the LOC number in the name of the
#      ortholog, or found from its RefSeq protein accession (KEGG cross-reference ncbi-proteinid).
# A gene set is made for each KEGG reference pathway (ko): the genes carrying a KO that belongs to the pathway.
#
# This script queries the KEGG database, so its output follows the KEGG release current when it is run. The gene
# sets used in the manuscript (KEGG release of 11 September 2026) are deposited as data/KEGG_pathway_to_gene.csv.
#
# Usage
#   Rscript build_KEGG_gene_sets.R <Bglabrata_orthologs.tsv> <GhostKOALA_KO_assignments.txt> <output_folder>
# Inputs
#   Bglabrata_orthologs.tsv   columns geneID, Bglabrata_XP (RefSeq protein accession), Bglabrata_GeneName
#   GhostKOALA output         two tab-separated columns without header: gene or protein ID, KO (empty when unassigned)
# Outputs
#   gene2ko.tsv               geneID, KO, source
#   KEGG_pathway_to_gene.csv  term (pathway), gene
#   KEGG_pathway_names.csv    pathway, name
# Requires R with KEGGREST and clusterProfiler (Bioconductor).

suppressPackageStartupMessages(library(KEGGREST))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("usage: build_KEGG_gene_sets.R Bglabrata_orthologs.tsv GhostKOALA_KO_assignments.txt output_folder")
orth_file <- args[1]; koala_file <- args[2]; out_dir <- args[3]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
ORG <- "bgt"                                                  # Biomphalaria glabrata in KEGG

g2o <- read.delim(orth_file, stringsAsFactors = FALSE)

# ---- B. glabrata ortholog -> KEGG gene: by GeneID (LOC number) and by protein accession
has_loc <- regexpr("LOC[0-9]{6,}", g2o$Bglabrata_GeneName) > 0
loc <- regmatches(g2o$Bglabrata_GeneName, regexpr("LOC[0-9]{6,}", g2o$Bglabrata_GeneName))
by_geneid <- data.frame(geneID = g2o$geneID[has_loc], kegg_gene = paste0(ORG, ":", sub("^LOC", "", loc)), stringsAsFactors = FALSE)
conv <- keggConv(ORG, "ncbi-proteinid")
cmap <- data.frame(prot = sub("\\.\\d+$", "", sub("^ncbi-proteinid:", "", names(conv))), kegg_gene = as.character(conv), stringsAsFactors = FALSE)
g2o$prot <- sub("\\.\\d+$", "", g2o$Bglabrata_XP)
by_protein <- unique(merge(g2o[, c("geneID", "prot")], cmap, by = "prot")[, c("geneID", "kegg_gene")])
kegg_genes <- unique(rbind(by_geneid, by_protein))

# ---- KEGG gene -> KO
lnk <- keggLink("ko", ORG)
komap <- unique(data.frame(kegg_gene = names(lnk), KO = sub("^ko:", "", as.character(lnk)), stringsAsFactors = FALSE))
from_ortholog <- unique(merge(kegg_genes, komap, by = "kegg_gene")[, c("geneID", "KO")])
from_ortholog$source <- "B_glabrata_ortholog"

# ---- GhostKOALA (rows without a KO have one field only)
parts <- strsplit(readLines(koala_file), "\t", fixed = TRUE)
keep <- vapply(parts, function(x) length(x) >= 2 && grepl("^K[0-9]{5}$", trimws(x[2])), logical(1))
koala <- unique(data.frame(geneID = sub("^(BSUD\\.[0-9]+).*$", "\\1", vapply(parts[keep], `[`, "", 1)),   # protein isoform -> gene
                           KO = trimws(vapply(parts[keep], `[`, "", 2)), stringsAsFactors = FALSE))
koala$source <- "GhostKOALA"

gene2ko <- unique(rbind(from_ortholog, koala)); gene2ko <- gene2ko[order(gene2ko$geneID, gene2ko$KO), ]
write.table(gene2ko, file.path(out_dir, "gene2ko.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
src <- tapply(gene2ko$source, gene2ko$geneID, function(x) paste(sort(unique(x)), collapse = " + "))
print(table(src))

# ---- pathway gene sets
kg <- clusterProfiler::download_KEGG("ko")
path2ko <- kg$KEGGPATHID2EXTID; path2ko$to <- sub("^ko:", "", path2ko$to)
t2g <- unique(merge(path2ko, unique(gene2ko[, c("geneID", "KO")]), by.x = "to", by.y = "KO")[, c("from", "geneID")])
colnames(t2g) <- c("term", "gene")
write.csv(t2g, file.path(out_dir, "KEGG_pathway_to_gene.csv"), row.names = FALSE)
write.csv(setNames(kg$KEGGPATHID2NAME, c("pathway", "name")), file.path(out_dir, "KEGG_pathway_names.csv"), row.names = FALSE)
cat(sprintf("%d genes with a KO; %d pathways, %d genes in at least one pathway\n",
            length(unique(gene2ko$geneID)), length(unique(t2g$term)), length(unique(t2g$gene))))
