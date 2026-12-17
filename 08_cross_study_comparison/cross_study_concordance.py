#!/usr/bin/env python3
"""Agreement in direction of change between Biomphalaria sudanica and published studies of B. glabrata and
B. pfeifferi (Supplementary Table S13: Study_coverage, Timecourse_grid and the concordant-gene sheets; Table 7).

The per-study sheets of Supplementary Table S13 hold, for every matched B. sudanica gene, the match evidence
(identity, coverage of both proteins, reciprocity, ortholog tier; see rbh_tier_ruleB.py) and the direction of change
reported by the study. From these sheets and the differential expression calls of Supplementary Table S1 this script

1. takes the B. sudanica direction of each gene in each comparison (Up or Down with both edgeR and DESeq2);
2. takes the published direction at the matched time point (where a study reports two lines or two time points for
   one comparison, a direction is used only when all reported values agree);
3. scores each gene of each paired comparison as concordant or discordant;
4. keeps the orthologs that meet the overlap rule: reciprocal best hit with at least 70% identity whose alignment
   covers at least 70% of one of the two proteins and, where it covers less than 70% of the other, at least 100
   residues of the B. sudanica protein. For Buddenborg et al. 2017 (transcript contigs), the contig must be linked to
   a B. glabrata gene with Strong or Moderate support and that gene must meet the rule; contigs of one gene are
   collapsed to the gene;
5. counts every B. sudanica gene once per comparison.

Usage: cross_study_concordance.py Table_S13.xlsx Table_S1.xlsx output_folder
Outputs
  comparisons.csv        one row per paired comparison: genes compared, Up/Up, Up/Down, Down/Up, Down/Down,
                         percent concordant
  study_coverage.csv     one row per study: genes matched, orthologs meeting the overlap rule, concordant and
                         discordant over the comparisons of Table 7
  concordant_genes.csv   one row per gene concordant in at least one comparison of Table 7: number of studies
                         (all, 8 and 24 h, 72 h), shared direction and the result in each comparison
Requires Python 3 with numpy, pandas and openpyxl."""
import sys, os, re
import numpy as np, pandas as pd

DIRECTION_STUDIES = ['Lekired2026', 'Pichon2026', 'Buddenborg2017', 'Lu2022', 'Lu2024']
OTHER_STUDIES = ['Li2022', 'Tetreau2017', 'Wu2017', 'Dinguirard2018']
# B. sudanica comparison in the sheet names -> contrast of Table S1
BSUD = {'K_8h': 'K_8h', 'K_24h': 'K_24h', 'K_72h_Infected': 'Kinf_72h', 'K_72h_Resisting': 'Kres_72h',
        'N_8h': 'N_8h', 'N_24h': 'N_24h', 'N_72h': 'N_72h'}
# published comparison -> columns of the study sheet that hold its direction
PUBLISHED = {
    'Lekired2026': {f'{cls}_{h}': [f'Lekired_{a}_{cls}_{h}', f'Lekired_{b}_{cls}_{h}']
                    for cls, a, b in (('S', 'iM', 'RIL108'), ('R', 'iBS90', 'RIL18')) for h in ('6h', '24h', '48h')},
    'Pichon2026': {'P6h_P12h': ['Pichon_P6h_Direction', 'Pichon_P12h_Direction'], 'P24h': ['Pichon_P24h_Direction']},
    'Buddenborg2017': {'Bpf_1d': ['Bpf_1d_gene'], 'Bpf_3d': ['Bpf_3d_gene']},
    'Lu2022': {'Mline_12h': ['Lu2022_SUS_Mline_12h_Direction'], 'Mline_2d': ['Lu2022_SUS_Mline_2day_Direction'],
               'BS90_12h': ['Lu2022_RES_BS90_12h_Direction'], 'BS90_2d': ['Lu2022_RES_BS90_2day_Direction']},
    'Lu2024': {'2dpi': ['Lu2024_2dpi_Direction']}}
# the comparisons of Table 7 (compatible exposure with susceptible snails, incompatible with resistant snails;
# 8 h with 6 to 12 h, 24 h with 24 h, 72 h with 48 h to 3 d; infected snails at 72 h)
MAIN = [('Lekired2026', 'K_8h', 'S_6h'), ('Lu2022', 'K_8h', 'Mline_12h'), ('Pichon2026', 'K_8h', 'P6h_P12h'),
        ('Lekired2026', 'K_24h', 'S_24h'), ('Buddenborg2017', 'K_24h', 'Bpf_1d'), ('Pichon2026', 'K_24h', 'P24h'),
        ('Lekired2026', 'K_72h_Infected', 'S_48h'), ('Buddenborg2017', 'K_72h_Infected', 'Bpf_3d'),
        ('Lu2024', 'K_72h_Infected', '2dpi'), ('Lu2022', 'K_72h_Infected', 'Mline_2d'),
        ('Lekired2026', 'N_8h', 'R_6h'), ('Lu2022', 'N_8h', 'BS90_12h'), ('Lekired2026', 'N_24h', 'R_24h'),
        ('Lekired2026', 'N_72h', 'R_48h'), ('Lu2022', 'N_72h', 'BS90_2d')]
# further comparisons scored but not in Table 7 (resisting snails at 72 h)
EXTRA = [('Lekired2026', 'K_72h_Resisting', 'S_48h'), ('Buddenborg2017', 'K_72h_Resisting', 'Bpf_3d'),
         ('Lu2024', 'K_72h_Resisting', '2dpi'), ('Lu2022', 'K_72h_Resisting', 'Mline_2d')]

s13, s1, out = sys.argv[1:4]
os.makedirs(out, exist_ok=True)
calls = pd.read_excel(s1, sheet_name='All_genes', usecols=['geneID'] + [f'{c}_{m}' for c in BSUD.values() for m in ('edgeR', 'DESeq2')])
calls = calls[calls.geneID.notna()].set_index('geneID')
x = pd.ExcelFile(s13)


def bsud_direction(gene, comparison):
    if gene not in calls.index: return None
    e, d = calls.at[gene, BSUD[comparison] + '_edgeR'], calls.at[gene, BSUD[comparison] + '_DESeq2']
    return e if (e == d and e in ('Up', 'Down')) else None


def published_direction(row, columns):
    v = {str(row[c]).capitalize() for c in columns if isinstance(row[c], str)} & {'Up', 'Down'}
    return v.pop() if len(v) == 1 else None


def overlap_rule(study, t):
    if study == 'Buddenborg2017':
        tier, idn = t['Link2_Tier'].astype(str), t['Link2_PercentIdentity']
        cb, cs = t['Link2_Coverage_BSUD_pct'], t['Link2_Coverage_BB02_pct']
        link1 = t['Bridge_verdict'].astype(str).str.startswith(('Strong', 'Moderate'))
    else:
        tier, idn = t['Ortholog_Tier'].astype(str), t['Forward_PercentIdentity']
        cb, cs = t['Coverage_BSUD_pct'], t['Coverage_Study_pct']; link1 = True
    idn, cb, cs = (pd.to_numeric(v, errors='coerce') for v in (idn, cb, cs))
    lo, hi = np.minimum(cb, cs), np.maximum(cb, cs)
    aligned = pd.to_numeric(t['Aligned_residues_BSUD'], errors='coerce')          # coverage x length of the B. sudanica protein
    return tier.str.startswith('Confirmed ortholog (RBH') & link1 & (idn >= 70) & ((lo >= 70) | ((hi >= 70) & (aligned >= 100)))


records, coverage = [], []
for study in DIRECTION_STUDIES + OTHER_STUDIES:
    t = x.parse(study); t = t[t['BSUD_GeneID'].astype(str).str.startswith('BSUD')].copy()
    t['rule'] = overlap_rule(study, t)
    if study == 'Buddenborg2017': t = t.sort_values('rule', ascending=False, kind='stable')   # a gene qualifies when any of its contigs does
    g = t.drop_duplicates('BSUD_GeneID')
    coverage.append({'Study': study, 'Genes matched': t['BSUD_GeneID'].nunique(), 'Orthologs meeting the overlap rule': int(g['rule'].sum())})
    if study not in DIRECTION_STUDIES: continue
    for st, bs, pub in MAIN + EXTRA:
        if st != study: continue
        for _, r in g.iterrows():
            b, p = bsud_direction(r['BSUD_GeneID'], bs), published_direction(r, PUBLISHED[study][pub])
            if b is None or p is None: continue
            records.append((study, f'{bs}_vs_{pub}', (st, bs, pub) in MAIN, r['BSUD_GeneID'], bool(r['rule']), b, p))
R = pd.DataFrame(records, columns=['study', 'comparison', 'main', 'gene', 'rule', 'bsud', 'published'])
R['concordant'] = R.bsud == R.published
Q = R[R.rule]

rows = []
for (study, comp), s in Q.groupby(['study', 'comparison'], sort=False):
    n = lambda b, p: int(((s.bsud == b) & (s.published == p)).sum())
    rows.append({'Study': study, 'Comparison': comp, 'In Table 7': 'yes' if s.main.iloc[0] else 'no', 'Genes compared': len(s),
                 'Up/Up': n('Up', 'Up'), 'Up/Down': n('Up', 'Down'), 'Down/Up': n('Down', 'Up'), 'Down/Down': n('Down', 'Down'),
                 'Percent concordant': round(100 * s.concordant.mean(), 1)})
pd.DataFrame(rows).to_csv(os.path.join(out, 'comparisons.csv'), index=False)

M = Q[Q.main]
cov = pd.DataFrame(coverage).set_index('Study')
for study, s in M.groupby('study'):
    cov.loc[study, 'Concordant'] = int(s.concordant.sum()); cov.loc[study, 'Discordant'] = int((~s.concordant).sum())
    cov.loc[study, 'Percent concordant'] = round(100 * s.concordant.mean(), 1)
cov.to_csv(os.path.join(out, 'study_coverage.csv'))

early = M.comparison.str.contains(r'_(?:8h|24h)_vs_')
kind = lambda c: 'compatible' if c.startswith('K_') else 'incompatible'
for label, s in (('compatible', M[M.comparison.map(kind) == 'compatible']), ('incompatible', M[M.comparison.map(kind) == 'incompatible'])):
    print(f'{label} comparisons pooled: {len(s)} gene comparisons, {100 * s.concordant.mean():.0f}% concordant')
C = M[M.concordant]
table = M.assign(cell=np.where(M.concordant, 'concordant ', 'discordant ') + M.bsud + '/' + M.published).pivot(index='gene', columns='comparison', values='cell')
G = pd.DataFrame({'Studies concordant': C.groupby('gene').study.nunique(),
                  'Studies concordant at 8 or 24 h': C[early.reindex(C.index)].groupby('gene').study.nunique(),
                  'Studies concordant at 72 h': C[~early.reindex(C.index)].groupby('gene').study.nunique(),
                  'Shared direction': C.groupby('gene').bsud.agg(lambda v: v.iloc[0] if v.nunique() == 1 else 'Mixed')}).fillna(0)
G = G.join(table.reindex(columns=[f'{bs}_vs_{pub}' for _, bs, pub in MAIN]))
G.index.name = 'BSUD gene'
G.sort_values(['Studies concordant'], ascending=False).to_csv(os.path.join(out, 'concordant_genes.csv'))
print(f'{len(G)} genes concordant in at least one comparison; {int((G["Studies concordant"] >= 2).sum())} with two or more studies, '
      f'{int((G["Studies concordant"] >= 3).sum())} with three or more; {int((G["Studies concordant at 8 or 24 h"] >= 1).sum())} at 8 or 24 h, '
      f'{int((G["Studies concordant at 72 h"] >= 1).sum())} at 72 h')
