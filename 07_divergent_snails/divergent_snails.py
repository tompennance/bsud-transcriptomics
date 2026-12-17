#!/usr/bin/env python3
"""Two divergent libraries: a resisting snail at 72 hours (KK72_17) and a snail exposed to the incompatible
schistosome at 24 hours (KN24_5) (Supplementary Table S7).

libraries.csv
    For each of the 100 libraries: schistosome reads; mean Spearman correlation of its expression values with those
    of each of the other 99 libraries; number of genes silent in the library (log2 CPM <= SILENT) and expressed in
    the others (median of the other 99 libraries >= EXPRESSED); number of genes far from the other snails sampled at
    the same time point (more than three robust standard deviations, 1.4826 x the median absolute deviation, and
    more than 1 log2 unit from their median).
KK72_17_silent_genes.csv
    Genes silent in KK72_17 and expressed in the other snails, as defined above.
KN24_5_upregulated_genes.csv
    Genes upregulated by the incompatible schistosome at 24 hours (edgeR and DESeq2), with the expression of each
    exposed snail and the controls. Share of the difference from controls kept without KN24_5 = (mean of the other
    four exposed snails - mean of controls) / (mean of the five exposed snails - mean of controls). A gene depends
    on KN24_5 when less than half of the difference is kept, and is induced in KN24_5 alone when, in addition, at
    most one of the other four snails is above every control.

Usage: divergent_snails.py logCPM_TMM.tsv sample_groups.tsv Table_S1.xlsx Table_S2.xlsx output_folder
  logCPM_TMM.tsv   written by 01_differential_expression/differential_expression.R
  Table_S1.xlsx    sheet All_genes: geneID, Gene_Name, Category, Contig, LG and the N_24h calls and fold change
  Table_S2.xlsx    sheet Per_library: Sample, S_mansoni_reads
Requires Python 3 with numpy, pandas and openpyxl."""
import sys, os
import numpy as np, pandas as pd, openpyxl

SILENT, EXPRESSED = -1.5, 3.0
logcpm, groups, s1, s2, out = sys.argv[1:6]
os.makedirs(out, exist_ok=True)


def read_sheet(path, sheet, columns):
    it = openpyxl.load_workbook(path, read_only=True)[sheet].iter_rows(values_only=True)
    header = list(next(it)); idx = [header.index(c) for c in columns]
    return pd.DataFrame([[r[i] for i in idx] for r in it if r[idx[0]] is not None], columns=columns).set_index(columns[0])


L = pd.read_csv(logcpm, sep='\t', index_col=0)
sg = pd.read_csv(groups, sep='\t', index_col=0).iloc[:, 0].reindex(L.columns)
ag = read_sheet(s1, 'All_genes', ['geneID', 'Gene_Name', 'Category', 'Contig', 'LG', 'N_24h_edgeR', 'N_24h_DESeq2', 'N_24h_log2FC_edgeR'])
reads = read_sheet(s2, 'Per_library', ['Sample', 'S_mansoni_reads'])['S_mansoni_reads'].astype(int)

# ---- every library
C = L.corr(method='spearman'); meancorr = (C.sum() - 1) / (L.shape[1] - 1)
time_point = sg.map(lambda g: ''.join(ch for ch in g if ch.isdigit()))
silent, far = {}, {}
for s in L.columns:
    others = L.drop(columns=s)
    silent[s] = int(((L[s] <= SILENT) & (others.median(axis=1) >= EXPRESSED)).sum())
    same = L[[c for c in L.columns if time_point[c] == time_point[s] and c != s]]
    med = same.median(axis=1); mad = same.sub(med, axis=0).abs().median(axis=1) * 1.4826
    d = L[s] - med; z = d / mad.replace(0, np.nan)
    far[s] = int(((z.abs() > 3) & (d.abs() > 1)).sum())
LIB = pd.DataFrame({'Snail (library)': L.columns, 'Group': sg.values, 'Schistosome reads': reads.reindex(L.columns).values,
                    'Mean correlation with the other 99 libraries': meancorr.round(3).values,
                    'Genes silent in this library and expressed in the others': [silent[s] for s in L.columns],
                    'Genes far from the other snails of the same time point': [far[s] for s in L.columns]})
LIB.to_csv(os.path.join(out, 'libraries.csv'), index=False)

# ---- KK72_17: silent genes
s = 'KK72_17'; others = L.drop(columns=s); med = others.median(axis=1)
g = L.index[(L[s] <= SILENT) & (med >= EXPRESSED)]
K = pd.DataFrame({'Gene ID': g, 'Gene name': ag.Gene_Name.reindex(g).values, 'Functional category': ag.Category.reindex(g).values,
                  'Contig': ag.Contig.reindex(g).values, 'Linkage group': ag.LG.reindex(g).values,
                  'KK72_17 (log2 CPM)': L.loc[g, s].round(2).values, 'Other 99 snails: median (log2 CPM)': med[g].round(2).values,
                  'Other 99 snails: minimum (log2 CPM)': others.loc[g].min(axis=1).round(2).values,
                  'Other snails in which the gene is also silent': (others.loc[g] <= SILENT).sum(axis=1).values})
K.sort_values('Other 99 snails: median (log2 CPM)', ascending=False).to_csv(os.path.join(out, 'KK72_17_silent_genes.csv'), index=False)

# ---- KN24_5: genes upregulated by the incompatible schistosome at 24 h
s = 'KN24_5'
n24 = [s] + sorted([c for c in L.columns if sg[c] == 'N24' and c != s], key=lambda x: int(x.split('_')[1]))
c24 = list(sg.index[sg == 'C24']); o4 = n24[1:]
up = ag.index[(ag.N_24h_edgeR == 'Up') & (ag.N_24h_DESeq2 == 'Up')]; X = L.loc[up]
cm, cmax = X[c24].mean(axis=1), X[c24].max(axis=1)
kept = (X[o4].mean(axis=1) - cm) / (X[n24].mean(axis=1) - cm)
above = X[o4].gt(cmax, axis=0).sum(axis=1)
dep = kept < 0.5; alone = dep & (above <= 1)
N = pd.DataFrame({'Gene ID': up, 'Gene name': ag.Gene_Name.reindex(up).values, 'Functional category': ag.Category.reindex(up).values,
                  'log2FC, incompatible 24 h vs control (edgeR)': pd.to_numeric(ag.N_24h_log2FC_edgeR.reindex(up)).round(2).values})
for c in n24: N[f'{c} (log2 CPM)'] = X[c].round(2).values
N['Controls, 24 h: mean (log2 CPM)'] = cm.round(2).values; N['Controls, 24 h: maximum (log2 CPM)'] = cmax.round(2).values
N['KN24_5 minus the highest of the other four (log2)'] = (X[s] - X[o4].max(axis=1)).round(2).values
N['Other four snails above every control'] = above.values
N['Share of the difference from controls kept without KN24_5'] = kept.round(2).values
N['Depends on KN24_5'] = np.where(dep, 'yes', 'no'); N['Induced in KN24_5 alone'] = np.where(alone, 'yes', 'no')
N.sort_values(['Depends on KN24_5', 'KN24_5 minus the highest of the other four (log2)'], ascending=[False, False]) \
    .to_csv(os.path.join(out, 'KN24_5_upregulated_genes.csv'), index=False)

lib = LIB.set_index('Snail (library)'); rest = lib.drop(index='KK72_17'); pdm = N['Functional category'] == 'Pathogen defense'
print(f'KK72_17: {len(K)} silent genes; mean correlation {lib.at["KK72_17", "Mean correlation with the other 99 libraries"]} '
      f'(next lowest {rest.iloc[:, 2].min()}); most silent genes in any other library {int(rest.iloc[:, 3].max())}')
print(f'KN24_5: {len(N)} genes upregulated at 24 h by the incompatible schistosome, {int(dep.sum())} depend on KN24_5; '
      f'Pathogen defense: {int(pdm.sum())} genes, {int((pdm & (N["Induced in KN24_5 alone"] == "yes")).sum())} induced in KN24_5 alone')
