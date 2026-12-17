#!/usr/bin/env python3
"""Lists of differentially expressed genes and ranked gene lists for the enrichment analyses.

For each of the seven comparisons of exposed snails with controls, from the output of differential_expression.R:
  gene_lists/<comparison>_up.txt, <comparison>_down.txt
      genes significant with both edgeR (FDR < 0.05) and DESeq2 (adjusted p < 0.05) in the same direction;
      input of the Gene Ontology enrichment (02_GO_enrichment)
  ranked_lists/<comparison>.rnk
      every tested gene with the statistic sign(log2 fold change) x -log10(p), from edgeR;
      input of the KEGG gene set enrichment analysis (03_KEGG_GSEA)

Usage: make_gene_lists.py DE_results.tsv output_folder
Requires Python 3 with pandas and numpy."""
import sys, os
import numpy as np, pandas as pd

COMPARISONS = ['K_8h', 'N_8h', 'K_24h', 'N_24h', 'Kres_72h', 'Kinf_72h', 'N_72h']
ALPHA = 0.05

de_file, out = sys.argv[1:3]
d = pd.read_csv(de_file, sep='\t', index_col=0)
os.makedirs(os.path.join(out, 'gene_lists'), exist_ok=True)
os.makedirs(os.path.join(out, 'ranked_lists'), exist_ok=True)
for c in COMPARISONS:
    lfc_e, lfc_d = d[c + '_log2FC_edgeR'], d[c + '_log2FC_DESeq2']
    sig = (d[c + '_FDR_edgeR'] < ALPHA) & (d[c + '_padj_DESeq2'] < ALPHA) & (np.sign(lfc_e) == np.sign(lfc_d))
    for name, mask in (('up', sig & (lfc_e > 0)), ('down', sig & (lfc_e < 0))):
        with open(os.path.join(out, 'gene_lists', f'{c}_{name}.txt'), 'w') as fh:
            fh.write('\n'.join(d.index[mask]) + '\n')
    rank = np.sign(lfc_e) * -np.log10(d[c + '_rawP_edgeR'])
    rank.to_csv(os.path.join(out, 'ranked_lists', f'{c}.rnk'), sep='\t', header=False)
    print(f'{c}: {int((sig & (lfc_e > 0)).sum())} up, {int((sig & (lfc_e < 0)).sum())} down, {len(rank)} ranked')
