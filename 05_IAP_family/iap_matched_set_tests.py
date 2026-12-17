#!/usr/bin/env python3
"""Family-level tests of the inhibitor-of-apoptosis (IAP) gene family (Table 6; Supplementary Table S12, sheets
Significant_gene_counts and Matched_set_tests).

  - family: the tested genes listed in IAP_family_77.txt (the 77 tested genes of Supplementary Table S12)
  - fold changes, FDR, expression level (logCPM) and protein length: edgeR columns of Supplementary Table S1 (All_genes)
  - background: every other tested gene
  - Mann-Whitney test on fold changes, exact binomial test on the proportion with a negative fold change,
    Fisher exact test on the proportion with FDR < 0.05
  - matched sets: 10,000 sets of the size of the family drawn from background genes matched to the family on
    expression level and protein length (same tenth of each; same tenth of expression level when fewer than five
    genes are available), compared with the family for the mean fold change and the number of significant members
All tests two-sided. The comparisons are computed in the order of CONTRASTS (which fixes the random numbers) and
written in the order of OUTPUT_ORDER.

Usage: iap_matched_set_tests.py Table_S1.xlsx IAP_family_77.txt output_folder
Requires Python 3 with numpy, pandas, scipy and openpyxl.
"""
import sys, os
import numpy as np
import pandas as pd
from scipy import stats

NPERM = 10000
SEED = 20261029

CONTRASTS = [
    ('8 h compatible',    'K_8h'),
    ('24 h compatible',   'K_24h'),
    ('72 h resisting',    'Kres_72h'),
    ('72 h infected',     'Kinf_72h'),
    ('8 h incompatible',  'N_8h'),
    ('24 h incompatible', 'N_24h'),
    ('72 h incompatible', 'N_72h'),
]

OUTPUT_ORDER = ['8 h incompatible', '24 h incompatible', '72 h incompatible', '8 h compatible', '24 h compatible', '72 h infected', '72 h resisting']

s1_path, family_path, outdir = sys.argv[1:4]
import openpyxl
_it = openpyxl.load_workbook(s1_path, read_only=True)['All_genes'].iter_rows(values_only=True)
_h = next(_it); ag = pd.DataFrame(list(_it), columns=_h)
for _c in ag.columns:
    if _c.endswith(('_log2FC_edgeR', '_FDR_edgeR')) or _c in ('logCPM', 'Length_aa'): ag[_c] = pd.to_numeric(ag[_c], errors='coerce')
fam = set(l.strip() for l in open(family_path) if l.strip())
print(f'family: {len(fam)} genes')
ag = ag.drop_duplicates('geneID').set_index('geneID')
ag['_fam'] = ag.index.isin(fam)
print(f'family genes present in All_genes: {int(ag["_fam"].sum())}')


def deciles(s, n=10):
    """Rank-based bin labels, robust to ties and NaN."""
    r = s.rank(method='first', pct=True)
    return np.clip((r * n).astype(float).fillna(-1).astype(int), -1, n - 1)


rows = []
perm_rows = []
rng_master = np.random.default_rng(SEED)

for label, pre in CONTRASTS:
    lfc = ag[f'{pre}_log2FC_edgeR']
    fdr = ag[f'{pre}_FDR_edgeR']
    tested = lfc.notna() & fdr.notna()
    t = ag.loc[tested].copy()
    t['lfc'] = lfc[tested]
    t['fdr'] = fdr[tested]
    t['sig'] = t['fdr'] < 0.05

    f = t[t['_fam']]
    b = t[~t['_fam']]
    n = len(f)

    # ---------------- direct comparisons with the background ----------------
    mw = stats.mannwhitneyu(f['lfc'], b['lfc'], alternative='two-sided').pvalue
    n_down = int((f['lfc'] < 0).sum())
    p_bg_down = float((b['lfc'] < 0).mean())
    binom = stats.binomtest(n_down, n, p_bg_down, alternative='two-sided').pvalue
    n_sig = int(f['sig'].sum())
    n_sig_down = int((f['sig'] & (f['lfc'] < 0)).sum())
    n_sig_up = n_sig - n_sig_down
    fam_rate = 100 * n_sig / n
    bg_rate = 100 * float(b['sig'].mean())
    tab = [[n_sig, n - n_sig],
           [int(b['sig'].sum()), int((~b['sig']).sum())]]
    odds, fisher_p = stats.fisher_exact(tab)

    # ------------------------- matched permutation --------------------------
    # bins computed on the tested set for this contrast so that the matching
    # pool is always genes that were actually tested in the same model
    t['_ebin'] = deciles(t['logCPM'])
    t['_lbin'] = deciles(t['Length_aa'])
    bpool = t[~t['_fam']]
    by_cell = {k: v.index.values for k, v in bpool.groupby(['_ebin', '_lbin'])}
    by_e = {k: v.index.values for k, v in bpool.groupby('_ebin')}
    pools = []
    for g in f.index:
        cell = (t.at[g, '_ebin'], t.at[g, '_lbin'])
        cand = by_cell.get(cell)
        if cand is None or len(cand) < 5:
            cand = by_e.get(cell[0], bpool.index.values)
        pools.append(cand)

    rng = np.random.default_rng(rng_master.integers(1 << 32))
    lfc_arr = t['lfc']
    sig_arr = t['sig']
    null_mean = np.empty(NPERM)
    null_nsig = np.empty(NPERM)
    for i in range(NPERM):
        pick = [p[rng.integers(len(p))] for p in pools]
        sub = lfc_arr.loc[pick]
        null_mean[i] = sub.mean()
        null_nsig[i] = sig_arr.loc[pick].sum()

    obs_mean = float(f['lfc'].mean())
    nm, ns = null_mean.mean(), null_mean.std(ddof=1)
    z_mean = (obs_mean - nm) / ns
    p_mean = 2 * min((null_mean >= obs_mean).mean(), (null_mean <= obs_mean).mean())
    p_mean = min(1.0, max(p_mean, 1 / NPERM))

    nsm, nss = null_nsig.mean(), null_nsig.std(ddof=1)
    z_nsig = (n_sig - nsm) / nss if nss > 0 else np.nan
    p_nsig = 2 * min((null_nsig >= n_sig).mean(), (null_nsig <= n_sig).mean())
    p_nsig = min(1.0, max(p_nsig, 1 / NPERM))

    rows.append(dict(contrast=label, n_tested=n, n_sig=n_sig, n_down=n_sig_down,
                     n_up=n_sig_up, iap_rate=round(fam_rate, 1),
                     genome_rate=round(bg_rate, 1),
                     fisher_p=fisher_p, odds_ratio=round(odds, 2)))
    perm_rows.append(dict(
        contrast=label, n=n,
        family_mean=round(obs_mean, 3),
        matched_set_mean=round(nm, 3),
        difference=round(obs_mean - nm, 3),
        z=round(z_mean, 2), p_perm=round(p_mean, 4),
        n_reduced=f'{n_down}/{n}',
        background_reduced_pct=round(100 * p_bg_down, 1),
        binomial_p=binom, mannwhitney_p=mw,
        n_sig=n_sig, expected_sig=round(nsm, 1),
        z_nsig=round(z_nsig, 2), p_nsig=round(p_nsig, 4)))

    print(f'\n{label}: n={n}  mean {obs_mean:+.3f}  matched {nm:+.3f}  '
          f'diff {obs_mean-nm:+.3f}  z {z_mean:+.2f}  p {p_mean:.4f}  '
          f'| {n_down}/{n} reduced (bg {100*p_bg_down:.1f}%, binom p {binom:.2g}, MWU p {mw:.2g})'
          f'\n    significant {n_sig} ({n_sig_down} down, {n_sig_up} up) = {fam_rate:.1f}% vs '
          f'background {bg_rate:.1f}%  OR {odds:.2f}  Fisher p {fisher_p:.4g}  '
          f'| expected {nsm:.1f} from matched sets, z {z_nsig:+.2f}, p {p_nsig:.4f}')

counts = pd.DataFrame(rows).set_index('contrast').loc[OUTPUT_ORDER].reset_index()
perm = pd.DataFrame(perm_rows).set_index('contrast').loc[OUTPUT_ORDER].reset_index()
os.makedirs(outdir, exist_ok=True)
counts.to_csv(os.path.join(outdir, 'IAP_significant_gene_counts.csv'), index=False)
perm.to_csv(os.path.join(outdir, 'IAP_matched_set_tests.csv'), index=False)
print('\nwritten both CSVs')
