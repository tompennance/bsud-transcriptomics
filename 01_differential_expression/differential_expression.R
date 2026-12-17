#!/usr/bin/env Rscript
# Differential expression of Biomphalaria sudanica genes after exposure to Schistosoma mansoni.
#
# One model is fitted to all 100 libraries (ten groups: three control groups, and snails exposed to the compatible
# or the incompatible schistosome sampled at 8, 24 and 72 hours, the 72-hour compatible group being divided into
# resisting and infected snails). Every comparison is a contrast of that model, tested with edgeR (quasi-likelihood
# F-test) and with DESeq2 (Wald test) on the same filtered genes. A gene is called differentially expressed in a
# comparison when both methods give an adjusted p-value below 0.05 and the same direction.
#
# Usage
#   Rscript differential_expression.R <gene_counts.tsv[.gz]> <sample_groups.tsv> <output_folder>
#
# Inputs
#   gene_counts.tsv    genes x libraries, raw read counts (HTSeq-count); first column = gene ID
#   sample_groups.tsv  two columns, library and group. Groups: C8, C24, C72 (controls); K8, K24 (compatible
#                      schistosome); K72 (compatible, 72 h, resisting: 100 or fewer schistosome reads);
#                      K72Sm (compatible, 72 h, infected: more than 100 schistosome reads); N8, N24, N72
#                      (incompatible schistosome)
#
# Outputs (in the output folder)
#   DE_results.tsv              for every tested gene: mean expression and, for every comparison, the edgeR and
#                               DESeq2 statistics and the call of each method (Up, Down or Not_Sig).
#                               Sign of fold changes: first group minus second (exposed minus control).
#   logCPM_TMM.tsv              expression of every tested gene in every library (edgeR, TMM-normalized,
#                               log2 counts per million, prior count 2)
#   DESeq2_normalized_counts.tsv
#   sessionInfo.txt
#
# Requires R with edgeR and DESeq2. The results in the manuscript were obtained with R 4.5.3, edgeR 4.8.2 and
# DESeq2 1.50.2.

suppressPackageStartupMessages({library(edgeR); library(DESeq2)})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("usage: differential_expression.R gene_counts.tsv sample_groups.tsv output_folder")
counts_file <- args[1]; groups_file <- args[2]; out_dir <- args[3]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
ALPHA <- 0.05

cn <- read.delim(counts_file, row.names = 1, check.names = FALSE)
sg <- read.delim(groups_file, stringsAsFactors = FALSE)
stopifnot(setequal(sg[[1]], colnames(cn)))
s <- colnames(cn)
g <- factor(sg[[2]][match(s, sg[[1]])])
L <- levels(g)
message(sprintf("%d genes, %d libraries, %d groups", nrow(cn), ncol(cn), length(L)))

# ---- comparisons: weights of the group means (each set sums to zero) ----
w <- function(...) { v <- setNames(rep(0, length(L)), L); a <- list(...); v[names(a)] <- unlist(a); v }
CONTRASTS <- list(
  K_8h    = w(K8 = 1, C8 = -1),            # compatible schistosome, 8 h, versus control
  N_8h    = w(N8 = 1, C8 = -1),            # incompatible schistosome, 8 h, versus control
  K_24h   = w(K24 = 1, C24 = -1),
  N_24h   = w(N24 = 1, C24 = -1),
  Kres_72h = w(K72 = 1, C72 = -1),         # compatible, 72 h, resisting snails versus control
  Kinf_72h = w(K72Sm = 1, C72 = -1),       # compatible, 72 h, infected snails versus control
  N_72h   = w(N72 = 1, C72 = -1),
  KvN_8h  = w(K8 = 1, N8 = -1),            # compatible versus incompatible schistosome
  KvN_24h = w(K24 = 1, N24 = -1),
  KvN_72h = w(K72 = 1/3, K72Sm = 2/3, N72 = -1),     # resisting and infected snails weighted by their numbers (6 and 12)
  Kinf_vs_Kres_72h = w(K72Sm = 1, K72 = -1),         # infected versus resisting snails
  Kall_72h = w(K72 = 1/3, K72Sm = 2/3, C72 = -1))    # all snails exposed to the compatible schistosome, 72 h, versus control

# ---- edgeR ----
y <- DGEList(cn, group = g)
keep <- filterByExpr(y)
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y)
design <- model.matrix(~ 0 + g); colnames(design) <- L
y <- estimateDisp(y, design)
# legacy = FALSE selects the quasi-likelihood method of edgeR version 4, which is the default of edgeR 4.8.2, the
# version used for the manuscript. It is set here because the default of edgeR 4.0 is the earlier method.
fit <- glmQLFit(y, design, legacy = FALSE)
message(sprintf("%d genes kept by filterByExpr", sum(keep)))

# ---- DESeq2, same genes ----
dds <- DESeqDataSetFromMatrix(as.matrix(cn[keep, ]), data.frame(g = g, row.names = s), ~ g)
dds <- DESeq(dds, quiet = TRUE)
rn <- resultsNames(dds); ref <- L[1]

call <- function(lfc, padj) ifelse(!is.na(padj) & padj < ALPHA, ifelse(lfc > 0, "Up", "Down"), "Not_Sig")
out <- data.frame(geneID = rownames(y), logCPM = aveLogCPM(y), baseMean_DESeq2 = rowMeans(counts(dds, normalized = TRUE)))
for (n in names(CONTRASTS)) {
  v <- CONTRASTS[[n]]
  e <- topTags(glmQLFTest(fit, contrast = v), n = Inf, sort.by = "none")$table
  # DESeq2: a comparison of two groups is given by name (DESeq2 then sets the fold change to zero when both groups
  # have only zero counts); any other comparison is given as weights of the model coefficients (the intercept
  # cancels because the weights sum to zero).
  two_groups <- sum(v != 0) == 2 && all(sort(v[v != 0]) == c(-1, 1))
  if (two_groups) {
    r <- as.data.frame(results(dds, contrast = c("g", names(v)[v == 1], names(v)[v == -1]), alpha = ALPHA))
  } else {
    nv <- setNames(rep(0, length(rn)), rn)
    for (l in L[L != ref]) nv[sprintf("g_%s_vs_%s", l, ref)] <- v[l]
    r <- as.data.frame(results(dds, contrast = nv, alpha = ALPHA))
  }
  out[[paste0(n, "_log2FC_edgeR")]]  <- e$logFC
  out[[paste0(n, "_F_edgeR")]]       <- e$F
  out[[paste0(n, "_rawP_edgeR")]]    <- e$PValue
  out[[paste0(n, "_FDR_edgeR")]]     <- e$FDR
  out[[paste0(n, "_log2FC_DESeq2")]] <- r$log2FoldChange
  out[[paste0(n, "_lfcSE_DESeq2")]]  <- r$lfcSE
  out[[paste0(n, "_stat_DESeq2")]]   <- r$stat
  out[[paste0(n, "_rawP_DESeq2")]]   <- r$pvalue
  out[[paste0(n, "_padj_DESeq2")]]   <- r$padj
  out[[paste0(n, "_edgeR")]]         <- call(e$logFC, e$FDR)
  out[[paste0(n, "_DESeq2")]]        <- call(r$log2FoldChange, r$padj)
  both <- out[[paste0(n, "_edgeR")]] == out[[paste0(n, "_DESeq2")]] & out[[paste0(n, "_edgeR")]] != "Not_Sig"
  message(sprintf("%-18s edgeR %5d  DESeq2 %5d  both, same direction %5d (up %d, down %d)", n,
                  sum(out[[paste0(n, "_edgeR")]] != "Not_Sig"), sum(out[[paste0(n, "_DESeq2")]] != "Not_Sig"),
                  sum(both), sum(both & e$logFC > 0), sum(both & e$logFC < 0)))
}
write.table(out, file.path(out_dir, "DE_results.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(cpm(y, log = TRUE, prior.count = 2), file.path(out_dir, "logCPM_TMM.tsv"), sep = "\t", quote = FALSE, col.names = NA)
write.table(counts(dds, normalized = TRUE), file.path(out_dir, "DESeq2_normalized_counts.tsv"), sep = "\t", quote = FALSE, col.names = NA)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
