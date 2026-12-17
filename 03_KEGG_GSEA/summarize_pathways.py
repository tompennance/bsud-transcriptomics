#!/usr/bin/env python3
"""Summary of the KEGG gene set enrichment results: pathway groups and comparison across parasite lines.

For each comparison, the pathways with p < 0.05 are listed and grouped by the overlap of their leading-edge genes
(Jaccard index: genes in both leading edges / genes in either). Two pathways are linked when the overlap is 0.5 or
more; pathways linked directly or through other pathways form a group. The anchor of a group is its first pathway by
KEGG category (order of CATEGORIES) and, within the category, the one with the largest |NES|.

Across comparisons, pathways are grouped in the same way using the mean overlap over the comparisons in which both
are listed. Pathways with adjusted p < 0.05 in at least two comparisons whose NES differs between the two parasite
lines by DIVERGENCE or more at one or more time points are classed as "time-shifted" when the response to the
compatible schistosome repeats the response to the incompatible schistosome one sampling point later
(Lag_fit < DIVERGENCE) and as "divergent" otherwise. Lag_fit is the larger of |NES(N_8h) - NES(K_24h)| and
|NES(N_24h) - NES(K at 72 h)|, the K value at 72 h being the mean of Kinf_72h and Kres_72h.

Usage: summarize_pathways.py <folder with <comparison>_KEGG_GSEA.csv> <KEGG_pathway_names.tsv> <output_folder>
Outputs: <comparison>_pathways.csv for each comparison and All_comparisons.csv
Requires Python 3 with pandas and numpy."""
import sys, os, itertools, collections
import numpy as np, pandas as pd

COMPARISONS = ['N_8h', 'N_24h', 'N_72h', 'K_8h', 'K_24h', 'Kinf_72h', 'Kres_72h']
CATEGORIES = ['Metabolism', 'Genetic Information Processing', 'Cellular Processes',
              'Environmental Information Processing', 'Organismal Systems', 'Human Diseases']
JACCARD, DIVERGENCE, ALPHA = 0.5, 1.30, 0.05

gsea_dir, names_file, out = sys.argv[1:4]
os.makedirs(out, exist_ok=True)
nm = pd.read_csv(names_file, sep='\t').set_index('KEGG_ID')
R = {c: pd.read_csv(os.path.join(gsea_dir, f'{c}_KEGG_GSEA.csv')).set_index('ID') for c in COMPARISONS}
cat = lambda k: nm.at[k, 'KEGG_category']; name = lambda k: nm.at[k, 'Pathway']


def components(nodes, adj):
    seen, groups = set(), []
    for k in nodes:
        if k in seen: continue
        comp, stack = [], [k]
        while stack:
            x = stack.pop()
            if x in seen: continue
            seen.add(x); comp.append(x); stack.extend(adj[x] - seen)
        groups.append(comp)
    return groups


le, nes, listed = {}, {}, {}
for c in COMPARISONS:
    d = R[c]; ids = list(d.index[d.pvalue < ALPHA]); listed[c] = ids
    for k in ids: le[(k, c)] = set(d.at[k, 'core_enrichment'].split('/')); nes[(k, c)] = d.at[k, 'NES']
    J, adj = {}, collections.defaultdict(set)
    for a, b in itertools.combinations(ids, 2):
        A, B = le[(a, c)], le[(b, c)]; J[(a, b)] = J[(b, a)] = len(A & B) / len(A | B)
        if J[(a, b)] >= JACCARD: adj[a].add(b); adj[b].add(a)
    role, anchor = {}, {}
    for g in components(ids, adj):
        a = sorted(g, key=lambda k: (CATEGORIES.index(cat(k)), -abs(nes[(k, c)]), k))[0]
        for k in g: anchor[k] = a; role[k] = 'independent' if len(g) == 1 else ('anchor' if k == a else 'member')
    rows = []
    for k in ids:
        best = max((o for o in ids if o != k), key=lambda o: (J[(k, o)], abs(nes[(o, c)]), o), default=None)
        rows.append(dict(KEGG_ID=k, Pathway=name(k), KEGG_category=cat(k), Direction='UP in exposed' if nes[(k, c)] > 0 else 'DOWN in exposed',
                         Genes_in_pathway=d.at[k, 'setSize'], NES=nes[(k, c)], Leading_edge_n=len(le[(k, c)]), P_value=d.at[k, 'pvalue'],
                         FDR=d.at[k, 'p.adjust'], Group_role=role[k], Redundancy_group=anchor[k],
                         Shares_leading_edge_with=best if best is not None and J[(k, best)] >= JACCARD else '',
                         Leading_edge_genes=d.at[k, 'core_enrichment']))
    pd.DataFrame(rows).to_csv(os.path.join(out, f'{c}_pathways.csv'), index=False)
    n_grouped = sum(1 for v in role.values() if v != 'independent')
    print(f'{c}: {len(ids)} pathways with p < {ALPHA}, {int((d.loc[ids, "p.adjust"] < ALPHA).sum())} with adjusted p < {ALPHA}; '
          f'{sum(1 for v in role.values() if v == "anchor")} groups holding {n_grouped} pathways')

# ---- across comparisons
anywhere = sorted({k for c in COMPARISONS for k in listed[c]})
adj = collections.defaultdict(set)
for a, b in itertools.combinations(anywhere, 2):
    js = [len(le[(a, c)] & le[(b, c)]) / len(le[(a, c)] | le[(b, c)]) for c in COMPARISONS if (a, c) in le and (b, c) in le]
    if js and np.mean(js) >= JACCARD: adj[a].add(b); adj[b].add(a)
maxabs = lambda k: max(abs(nes[(k, c)]) for c in COMPARISONS if (k, c) in nes)
anchor, size = {}, {}
for g in components(anywhere, adj):
    a = sorted(g, key=lambda k: (CATEGORIES.index(cat(k)), -maxabs(k), k))[0]
    for k in g: anchor[k] = a; size[k] = len(g)
N = lambda k, c: R[c].at[k, 'NES'] if k in R[c].index else np.nan
rows = []
for k in anywhere:
    sig = [c for c in COMPARISONS if (k, c) in nes]
    n_fdr = sum(1 for c in COMPARISONS if k in R[c].index and R[c].at[k, 'p.adjust'] < ALPHA)
    cls, lag = '', np.nan
    if n_fdr >= 2:
        k72 = np.mean([N(k, 'Kinf_72h'), N(k, 'Kres_72h')])
        div = max(abs(N(k, 'N_8h') - N(k, 'K_8h')), abs(N(k, 'N_24h') - N(k, 'K_24h')), abs(N(k, 'N_72h') - k72))
        if div >= DIVERGENCE:
            lag = max(abs(N(k, 'N_8h') - N(k, 'K_24h')), abs(N(k, 'N_24h') - k72)); cls = 'time-shifted' if lag < DIVERGENCE else 'divergent'
    rows.append(dict(KEGG_ID=k, Pathway=name(k), KEGG_category=cat(k), Cluster_label=name(anchor[k]) if size[k] > 1 else '',
                     Redundancy_group=name(anchor[k]) if size[k] > 1 and anchor[k] != k else '', Group_n_pathways=size[k],
                     Response_class=cls, Lag_fit=round(lag, 2) if cls else '', Comparisons_significant=len(sig),
                     Comparisons_Up=sum(nes[(k, c)] > 0 for c in sig), Comparisons_Down=sum(nes[(k, c)] < 0 for c in sig),
                     **{c: (nes[(k, c)] if (k, c) in nes else '') for c in COMPARISONS}))
A = pd.DataFrame(rows); A.to_csv(os.path.join(out, 'All_comparisons.csv'), index=False)
print(f'{len(A)} pathways with p < {ALPHA} in at least one comparison; Response_class:', A.Response_class.value_counts().to_dict())
