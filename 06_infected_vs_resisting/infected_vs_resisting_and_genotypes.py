#!/usr/bin/env python3
"""Genes differing between infected and resisting snails 72 hours after exposure to the compatible schistosome:
dependence on individual snails, genotypes at the two regions of allelic variation, and their association with
infection status (Supplementary Table S6, sheets Genes_34, Genotypes_100_snails and Association_72h).

1. Genes: significant in the comparison of infected with resisting snails with both edgeR (FDR < 0.05) and DESeq2
   (adjusted p < 0.05), same direction.
2. Dependence on individual snails: the difference in mean log2 CPM between the two groups is recomputed leaving out
   each snail in turn, and each pair of snails. The share of the difference kept is the recomputed difference divided
   by the difference with all snails; the most influential snail (or pair) is the one whose omission leaves the
   smallest share. A gene depends on a single snail when less than half of the difference is kept without that snail.
3. Genotypes: where the two alleles of a gene are annotated as separate gene models, the share of the reads of the
   pair counted under each model gives the genotype of a snail. An allele is scored as present when it receives at
   least 5% of the reads of the pair. Linkage group 9: BSUD.19833 (allele A) / BSUD.9408 (allele B). Linkage group 1:
   seven pairs (PAIRS_LG1); the genotype of the region is the majority call of the seven.
4. Association: homozygotes for allele B (linkage group 9) or haplotype C (linkage group 1) against all other snails,
   between resisting and infected snails (Fisher's exact test, two-sided); independence of the two regions among
   the snails outside the comparison (chi-squared test).
5. Difference expected from genotype: for the genes in or next to the two regions (REGION_GENES), log2 CPM is
   regressed on treatment group and on the number of copies of allele B and of haplotype C in the snails outside
   the comparison; the difference expected between infected and resisting snails is the two slopes multiplied by
   the difference in mean copy number between the two groups.

Usage: infected_vs_resisting_and_genotypes.py DE_results.tsv logCPM_TMM.tsv gene_counts.tsv sample_groups.tsv out_folder
  (the first two files are written by 01_differential_expression/differential_expression.R)
Requires Python 3 with numpy, pandas, scipy and statsmodels."""
import sys, os, itertools
import numpy as np, pandas as pd
from scipy import stats
import statsmodels.formula.api as smf

CONTRAST = 'Kinf_vs_Kres_72h'
LG9 = ('BSUD.19833', 'BSUD.9408')                                    # allele A, allele B
PAIRS_LG1 = [('BSUD.2559', 'BSUD.20379'), ('BSUD.6804', 'BSUD.8999'), ('BSUD.9484', 'BSUD.16319'), ('BSUD.11031', 'BSUD.2878'),
             ('BSUD.12330', 'BSUD.13080'), ('BSUD.12346', 'BSUD.9131'), ('BSUD.15107', 'BSUD.15337')]
REFERENCE_LG1 = ('BSUD.11031', 'BSUD.2878')                          # haplotype C, haplotype D
REGION_GENES = ['BSUD.19833', 'BSUD.22910', 'BSUD.15108', 'BSUD.14320', 'BSUD.16197', 'BSUD.25029', 'BSUD.25030']
PRESENT_PCT = 5                                                      # an allele is present with at least 5% of the reads of the pair

de_f, cpm_f, cnt_f, grp_f, out = sys.argv[1:6]
os.makedirs(out, exist_ok=True)
D = pd.read_csv(de_f, sep='\t', index_col=0); L = pd.read_csv(cpm_f, sep='\t', index_col=0)
cnt = pd.read_csv(cnt_f, sep='\t', index_col=0)[L.columns]
sg = pd.read_csv(grp_f, sep='\t', index_col=0).iloc[:, 0].reindex(L.columns)
res, inf = list(sg.index[sg == 'K72']), list(sg.index[sg == 'K72Sm']); k18 = res + inf
others = [s for s in L.columns if s not in k18]

# ---- 1, 2: genes and dependence on individual snails
e, d = D[CONTRAST + '_log2FC_edgeR'], D[CONTRAST + '_log2FC_DESeq2']
genes = D.index[(D[CONTRAST + '_FDR_edgeR'] < 0.05) & (D[CONTRAST + '_padj_DESeq2'] < 0.05) & (np.sign(e) == np.sign(d))]
diff = lambda g, drop=(): L.loc[g, [s for s in inf if s not in drop]].mean() - L.loc[g, [s for s in res if s not in drop]].mean()
rows = []
for g in genes:
    full = diff(g)
    one = {s: diff(g, (s,)) / full for s in k18}; s1 = min(one, key=one.get)
    two = {p: diff(g, p) / full for p in itertools.combinations(k18, 2)}; p2 = min(two, key=two.get)
    rows.append({'Gene ID': g, 'Infected vs resisting log2FC (edgeR)': e[g], 'FDR (edgeR)': D.at[g, CONTRAST + '_FDR_edgeR'],
                 'Infected vs resisting log2FC (DESeq2)': d[g], 'Adjusted p (DESeq2)': D.at[g, CONTRAST + '_padj_DESeq2'],
                 'Observed difference in mean log2 CPM (infected minus resisting)': full,
                 'Share of the difference kept without the most influential snail': one[s1], 'Most influential snail': s1,
                 'Share of the difference kept without the two most influential snails': two[p2],
                 'Two most influential snails': ' and '.join(sorted(p2)),
                 'Depends on a single snail': 'yes' if one[s1] < 0.5 else 'no'})
G = pd.DataFrame(rows).set_index('Gene ID')
print(f'{len(G)} genes; {int((G["Depends on a single snail"] == "yes").sum())} depend on a single snail')

# ---- 3: genotypes
def genotype(first, second, names):
    """names = (homozygote for the first allele, heterozygote, homozygote for the second allele).
    An allele is present when it has at least 5% of the reads of the pair (integer arithmetic, so that a share of
    exactly 5% counts as present)."""
    total = first + second
    has_first, has_second = first * 100 >= PRESENT_PCT * total, second * 100 >= PRESENT_PCT * total
    return pd.Series(np.where(has_first & has_second, names[1], np.where(has_first, names[0], names[2])), index=first.index)
g9 = genotype(cnt.loc[LG9[0]], cnt.loc[LG9[1]], ('AA', 'AB', 'BB')); f9 = cnt.loc[LG9[0]] / (cnt.loc[LG9[0]] + cnt.loc[LG9[1]])
ref_c = cnt.loc[REFERENCE_LG1[0]] / (cnt.loc[REFERENCE_LG1[0]] + cnt.loc[REFERENCE_LG1[1]])      # share of haplotype C reads
calls = {}
for a, b in PAIRS_LG1:
    c_model, d_model = (a, b) if np.corrcoef(cnt.loc[a] / (cnt.loc[a] + cnt.loc[b]), ref_c)[0, 1] > 0 else (b, a)   # which gene model is haplotype C
    calls[f'{a} / {b}'] = genotype(cnt.loc[c_model], cnt.loc[d_model], ('CC', 'CD', 'DD'))
L1 = pd.DataFrame(calls); g1 = L1.mode(axis=1)[0]
GT = pd.DataFrame({'Group': sg, f'LG9: reads counted as {LG9[0]} (allele A)': cnt.loc[LG9[0]], f'LG9: reads counted as {LG9[1]} (allele B)': cnt.loc[LG9[1]],
                   'LG9: share of allele A reads': f9.round(3), 'LG9 genotype': g9,
                   f'LG1: reads counted as {REFERENCE_LG1[0]} (haplotype C)': cnt.loc[REFERENCE_LG1[0]],
                   f'LG1: reads counted as {REFERENCE_LG1[1]} (haplotype D)': cnt.loc[REFERENCE_LG1[1]], 'LG1: share of haplotype C reads': ref_c.round(3)})
for c in L1: GT['LG1 genotype at ' + c] = L1[c]
GT['LG1 genotype (majority of the seven gene pairs)'] = g1
GT.index.name = 'Snail (library)'; GT.to_csv(os.path.join(out, 'genotypes_100_snails.csv'))
print('LG9 genotypes', g9.value_counts().to_dict(), '| LG1 genotypes', g1.value_counts().to_dict(),
      '| snails with the same call at all seven LG1 pairs:', int((L1.nunique(axis=1) == 1).sum()))

# ---- 4: association with infection status
def assoc(region, pair, g, hom):
    c = lambda idx: int((g[idx] == hom).sum())
    p = stats.fisher_exact([[c(res), len(res) - c(res)], [c(inf), len(inf) - c(inf)]])[1]
    return {'Region': region, 'Gene pair': pair, 'Genotype tested': hom, f'Resisting snails (n = {len(res)}) with the genotype': c(res),
            f'Infected snails (n = {len(inf)}) with the genotype': c(inf), 'All snails with the genotype': int((g == hom).sum()),
            "Fisher's exact test, p": p}
A = [assoc('Linkage group 9', ' / '.join(LG9), g9, 'BB'), assoc('Linkage group 1', 'majority of the seven pairs', g1, 'CC')]
A += [assoc('Linkage group 1', c, L1[c], 'CC') for c in L1]
pd.DataFrame(A).to_csv(os.path.join(out, 'association_with_infection_status.csv'), index=False)
chi_p = stats.chi2_contingency(pd.crosstab(g9[others], g1[others]))[1]
print('LG9 p = %.4f | LG1 p = %.4f | independence of the two regions among the other %d snails: chi-squared p = %.2f'
      % (A[0]["Fisher's exact test, p"], A[1]["Fisher's exact test, p"], len(others), chi_p))

# ---- 5: difference expected from genotype
nB = g9.map({'AA': 0, 'AB': 1, 'BB': 2}); nC = g1.map({'DD': 0, 'CD': 1, 'CC': 2})
for g in REGION_GENES:
    df = pd.DataFrame({'y': L.loc[g, others], 'grp': sg[others], 'nB': nB[others], 'nC': nC[others]})
    fit = smf.ols('y ~ C(grp) + nB + nC', df).fit()
    G.loc[g, 'Difference expected from the association with genotype (log2)'] = (
        fit.params['nB'] * (nB[inf].mean() - nB[res].mean()) + fit.params['nC'] * (nC[inf].mean() - nC[res].mean()))
G.to_csv(os.path.join(out, 'genes_infected_vs_resisting.csv'))
