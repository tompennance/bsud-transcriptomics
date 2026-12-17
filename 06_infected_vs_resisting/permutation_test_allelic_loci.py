"""Permutation test (Supplementary Table S6): how often does chance give loci as strongly associated with infection
status (infected or resisting at 72 h, compatible schistosome) as the two regions of allelic variation?

Steps (nothing below uses the labels infected / resisting until step 4):
 1. Expression (log2 CPM) of every tested gene in the 100 snails, minus the mean of the snail's group;
    the 18 snails of the comparison are treated as one group, so the labels are not used.
 2. Genes with two discrete classes of snails: the 100 values are split in two (at least MIN_CLASS snails in
    each class) where the within-class sum of squares is smallest, and D = difference between the class means
    divided by the root mean of the two class variances. Unimodal data give D of about 2.6; genes with
    D >= D_MIN are kept. The snails of the lower class are the "low class" of the gene.
 3. Loci: genes whose values are correlated across the 100 snails (|r| >= R_MIN) are joined, and every
    connected set of genes is one locus, so that linked genes are counted once.
 4. For a gene, Fisher's exact test (two-sided) compares low-class against other snails between the six
    resisting and the twelve infected snails; the statistic of a locus is the smallest p among its genes.
    This is repeated for every way of choosing the resisting snails among the 18 (18,564 ways of choosing six).
 5. Reported: the share of assignments in which at least one locus, and in which at least two loci, reach a
    p-value as small as the one observed for the two regions.

Usage: permutation_test_allelic_loci.py logCPM.tsv sample_groups.tsv out_prefix [gene_annotation.tsv]
  logCPM.tsv         genes x 100 snails (logCPM_TMM.tsv written by 01_differential_expression/differential_expression.R)
  sample_groups.tsv  library, group (K72 = resisting, K72Sm = infected). For the sensitivity run in which KK72_17
                     (14 schistosome reads) is counted as infected, give a copy in which its group is K72Sm.
  gene_annotation    optional, tab-separated with columns geneID, Gene_Name, Contig, LG (from Table S1)
Requires numpy, pandas, scipy."""
import sys, itertools, numpy as np, pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.stats import hypergeom
D_MIN, R_MIN, MIN_CLASS = 4.0, 0.5, 5
SETTINGS = [(4.0, 0.5), (4.0, 0.7), (5.0, 0.5), (5.0, 0.7)]          # first = reported; the others = sensitivity
logcpm, groups, prefix = sys.argv[1:4]
L = pd.read_csv(logcpm, sep='\t', index_col=0); sg = pd.read_csv(groups, sep='\t', index_col=0).iloc[:, 0].reindex(L.columns)
ann = pd.read_csv(sys.argv[4], sep='\t', index_col=0) if len(sys.argv) > 4 else None
res = list(sg.index[sg == 'K72']); inf = list(sg.index[sg == 'K72Sm']); k18 = res + inf; N, n1 = len(k18), len(res)
assert L.shape[1] == 100; print('resisting', n1, 'infected', N - n1)
# 1 residuals, labels not used
blind = sg.replace({'K72Sm': 'K72'}); R = L.sub(L.T.groupby(blind.values).transform('mean').T)
# 2 two discrete classes
X = np.sort(R.values, axis=1); G, n = X.shape; c1 = np.cumsum(X, axis=1); c2 = np.cumsum(X ** 2, axis=1)
best = np.full(G, np.inf); cut = np.zeros(G, int)
for i in range(MIN_CLASS, n - MIN_CLASS + 1):
    sA, qA = c1[:, i - 1], c2[:, i - 1]; sB, qB = c1[:, -1] - sA, c2[:, -1] - qA
    w = (qA - sA ** 2 / i) + (qB - sB ** 2 / (n - i)); m = w < best; best[m] = w[m]; cut[m] = i
ar = np.arange(G); sA, qA = c1[ar, cut - 1], c2[ar, cut - 1]; sB, qB = c1[:, -1] - sA, c2[:, -1] - qA
vA = (qA - sA ** 2 / cut) / (cut - 1); vB = (qB - sB ** 2 / (n - cut)) / (n - cut - 1)
D = pd.Series((sB / (n - cut) - sA / cut) / np.sqrt((vA + vB) / 2), index=R.index)
thr = pd.Series((X[ar, cut - 1] + X[ar, cut]) / 2, index=R.index); nlow = pd.Series(cut, index=R.index)
print(f'genes {G}; median D {D.median():.2f}; D >= 4: {(D >= 4).sum()}; D >= 5: {(D >= 5).sum()}')
# all assignments of six snails to "resisting"; the first is the real one
combos = np.array(list(itertools.combinations(range(N), n1))); M = np.zeros((len(combos), N), dtype=np.float32)
M[np.arange(len(combos))[:, None], combos] = 1; assert (combos[0] == np.arange(n1)).all(); print('assignments', len(combos))
def fisher(K):
    pm = hypergeom.pmf(np.arange(n1 + 1), N, K, n1); return np.array([pm[pm <= pm[k] * (1 + 1e-9)].sum() for k in range(n1 + 1)])
def run(dmin, rmin):
    genes = D.index[D >= dmin]; A = np.abs(np.corrcoef(R.loc[genes].values)) >= rmin
    nloc, lab = connected_components(csr_matrix(A), directed=False)
    low = (R.loc[genes, k18].values < thr[genes].values[:, None]).astype(np.float32); K = low.sum(axis=1).astype(int)
    cnt = (M @ low.T).astype(int); P = np.ones(cnt.shape)
    for k in np.unique(K):
        if 0 < k < N: P[:, K == k] = fisher(k)[cnt[:, K == k]]
    Pl = np.ones((len(combos), nloc))
    for j in range(nloc): Pl[:, j] = P[:, lab == j].min(axis=1)
    obs = Pl[0]; srt = np.sort(Pl, axis=1); o = np.sort(obs)
    adj1 = lambda p: float((srt[:, 0] <= p + 1e-12).mean())          # at least one locus this strong
    adj2 = lambda p: float((srt[:, 1] <= p + 1e-12).mean())          # at least two loci this strong
    T = pd.DataFrame({'gene': genes, 'locus': lab, 'D': D[genes].round(2).values, 'low_class_snails_of_100': nlow[genes].values, 'low_class_among_18': K,
                      'low_class_resisting_of_6': cnt[0], 'low_class_infected_of_12': K - cnt[0], 'fisher_p': P[0]})
    if ann is not None:
        for c in ('Gene_Name', 'Contig', 'LG'): T[c] = ann[c].reindex(genes).values
    return dict(dmin=dmin, rmin=rmin, genes=len(genes), loci=nloc, informative=int((Pl.min(axis=0) < 1).sum()), best=float(o[0]), second=float(o[1]),
                p_one=adj1(o[0]), p_two=adj2(o[1])), T, obs, adj1
rows = []
for s, (dmin, rmin) in enumerate(SETTINGS):
    r, T, obs, adj1 = run(dmin, rmin); rows.append(r)
    print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()})
    if s == 0:
        T['locus_fisher_p'] = T.locus.map(dict(enumerate(obs))); T['share_of_assignments_with_a_locus_this_strong'] = T.locus_fisher_p.map(lambda p: round(adj1(p), 4))
        order = {j: i + 1 for i, j in enumerate(np.argsort(obs, kind='stable'))}; T['locus'] = T.locus.map(order)
        T.sort_values(['locus', 'fisher_p', 'gene']).to_csv(prefix + '_genes_and_loci.csv', index=False)
        for j in (1, 2):
            g = T[T.locus == j].sort_values('fisher_p'); print('  locus', j, 'genes', len(g), 'p', round(g.locus_fisher_p.iloc[0], 4), list(g.gene[:5]), (g.LG.value_counts(dropna=False).to_dict() if ann is not None else ''))
pd.DataFrame(rows).to_csv(prefix + '_summary.csv', index=False)
