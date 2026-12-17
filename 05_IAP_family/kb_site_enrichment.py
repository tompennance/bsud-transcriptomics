#!/usr/bin/env python3
"""kappaB sites in the promoters of the inhibitor-of-apoptosis (IAP) family (Supplementary Table S12, sheets
kB_site_enrichment, kB_sites_per_gene and kB_sites_vs_response).

Promoters (2,000 bp upstream of the start codon) are scanned on both strands with three JASPAR 2024 position weight
matrices (RELA MA0107.1, Dif MA2213.1, dl MA0022.1): log2-odds scores against a uniform base composition
(pseudocount 0.01), overlapping hits merged into one site. The number of sites per promoter in the family is compared
with 5,000 random sets of other genes matched to the family on promoter GC content (tenths). The test is repeated
with one gene drawn from each tandem array (200 draws, 1,000 matched sets each; median fold and p reported) and for
caspase genes as a negative control. The distance of sites from the start codon is compared between family and
background (Fisher's exact test, within 500 bp; Mann-Whitney test), and the number of sites is related to the fold
change 24 hours after exposure to the compatible schistosome within the family (Spearman correlation).

Usage: kb_site_enrichment.py IAP_promoters.fa promoters_all_genes_2kb.fa[.gz] JASPAR2024_metazoan.homer.motifs \
           Table_S12.xlsx Table_S1.xlsx output_folder
  IAP_promoters.fa         promoters of the family (sequence names = gene IDs); sequences of genes that are not in
                           the family table are ignored
  promoters_all_genes      promoters of all genes with a resolved strand; family genes and the other sequences of
                           IAP_promoters.fa are left out of the background
  Table_S12.xlsx           sheet All_BIR_genes (columns geneID and Tandem array; header in the third row)
  Table_S1.xlsx            sheet All_genes (Gene_Name, K_24h_log2FC_edgeR, K_24h_edgeR, K_24h_DESeq2)
Outputs: kB_site_enrichment.csv, kB_sites_per_gene.csv, kB_sites_vs_response.csv
Requires Python 3 with numpy, pandas, scipy and openpyxl."""
import sys, os, gzip
import pandas as pd, numpy as np
from scipy import stats
rng = np.random.default_rng(20261108)
iap_fa, bg_fa, motif_file, s12_file, s1_file, out_dir = sys.argv[1:7]
os.makedirs(out_dir, exist_ok=True)
def readfa(f):
    d = {}; k = None
    for l in (gzip.open(f, 'rt') if f.endswith('.gz') else open(f)):
        l = l.strip()
        if l.startswith('>'): k = l[1:].split()[0]; d[k] = []
        elif k: d[k].append(l.upper())
    return {k: ''.join(v) for k, v in d.items()}
P97 = readfa(iap_fa); BG = readfa(bg_fa)
s3 = pd.read_excel(s12_file, sheet_name='All_BIR_genes', header=2, dtype=str)
s3 = s3[s3.geneID.astype(str).str.startswith('BSUD')]
fam = s3.geneID.tolist(); arrays = dict(zip(s3.geneID, s3['Tandem array']))
IAP = {g: P97[g] for g in fam if g in P97}
print('family', len(fam), '| with promoter', len(IAP), '| without', [g for g in fam if g not in P97])
BGc = {g: s for g, s in BG.items() if g not in fam and g not in P97}
print('background promoters', len(BGc))
s1 = pd.read_excel(s1_file, sheet_name='All_genes', usecols=['geneID', 'Gene_Name', 'K_24h_log2FC_edgeR', 'K_24h_edgeR', 'K_24h_DESeq2'])
s1 = s1[s1.geneID.notna()].set_index('geneID')
caspases = [g for g in s1.index if 'caspase' in str(s1.at[g, 'Gene_Name']).lower() and g in BGc]
print('caspase genes with promoters', len(caspases))

# ---- matrices ----
def load_motifs(f):
    out = {}
    for blk in open(f).read().split('>')[1:]:
        lines = blk.strip().split('\n'); hdr = lines[0].split('\t'); name = hdr[1]
        M = np.array([[float(x) for x in l.split()] for l in lines[1:]])
        out[name] = M
    return out
MOT = load_motifs(motif_file)
USE = {'RELA (human, MA0107.1)': 'MA0107.1/RELA/JASPAR-vertebrates', 'Dif (Drosophila, MA2213.1)': 'MA2213.1/Dif/JASPAR-insects', 'dl/Dorsal (Drosophila, MA0022.1)': 'MA0022.1/dl/JASPAR-insects'}
def pwm(M, pc=0.01):
    M = (M + pc) / (M + pc).sum(1, keepdims=True); return np.log2(M / 0.25)
IDX = {'A': 0, 'C': 1, 'G': 2, 'T': 3}
def encode(s): return np.array([IDX.get(c, -1) for c in s])
def scan(seq_idx, L):
    """max over both strands of PWM score at each position; returns array of scores (len n-w+1)"""
    n = len(seq_idx); w = L.shape[0]
    if n < w: return np.array([])
    sc = np.zeros(n - w + 1); rc = np.zeros(n - w + 1)
    Lrc = L[::-1, ::-1]
    for k in range(w):
        col = seq_idx[k:n - w + 1 + k]
        valid = col >= 0
        sc += np.where(valid, L[k, np.clip(col, 0, 3)], -5); rc += np.where(valid, Lrc[k, np.clip(col, 0, 3)], -5)
    return np.maximum(sc, rc)
def sites(seq, L, thr):
    s = scan(encode(seq), L); pos = np.where(s >= thr)[0]
    # merge overlapping hits (within motif width) to count distinct sites
    w = L.shape[0]; out = []
    for p in pos:
        if not out or p - out[-1] >= w: out.append(p)
    return out
def gc(seq): return (seq.count('G') + seq.count('C')) / max(1, len(seq))

# ---- GC-decile matched permutation ----
bg_ids = list(BGc); bg_gc = np.array([gc(BGc[g]) for g in bg_ids]); dec_edges = np.quantile(bg_gc, np.linspace(0, 1, 11)); dec_edges[-1] += 1e-9
def decile(v): return int(np.clip(np.searchsorted(dec_edges, v, side='right') - 1, 0, 9))
bg_dec = np.array([decile(v) for v in bg_gc]); pools = {d: np.where(bg_dec == d)[0] for d in range(10)}
def matched_sets(target_ids, n_perm):
    tdec = [decile(gc(IAP[g] if g in IAP else BGc[g])) for g in target_ids]
    counts = np.bincount(tdec, minlength=10); sets = []
    for _ in range(n_perm):
        idx = np.concatenate([rng.choice(pools[d], c, replace=False) for d, c in enumerate(counts) if c])
        sets.append(idx)
    return sets
results = []; persite = {}
bg_counts_cache = {}
for mname, key in USE.items():
    L = pwm(MOT[key]); mx = L.max(1).sum()
    THR = {'RELA (human, MA0107.1)': [('log2-odds >= 11 (primary threshold)', 11.0), ('>= 10', 10.0), ('>= 12', 12.0), ('>= 9', 9.0), ('>= 8', 8.0)], 'Dif (Drosophila, MA2213.1)': [('log2-odds >= 9 (primary threshold)', 9.0), ('>= 10', 10.0), ('>= 11', 11.0), ('>= 12', 12.0)], 'dl/Dorsal (Drosophila, MA0022.1)': [('log2-odds >= 9', 9.0), ('>= 10', 10.0), ('>= 11', 11.0)]}
    print(mname, 'max score', round(mx, 2), file=sys.stderr)
    for thr_label, thr in THR[mname]:
        bgc = np.array([len(sites(BGc[g], L, thr)) for g in bg_ids]); bg_counts_cache[(mname, thr_label)] = bgc
        def test(target, label, n_perm=5000):
            obs = np.array([len(sites(target[g], L, thr)) for g in target]); om = obs.mean()
            sets = matched_sets(list(target), n_perm); pm = np.array([bgc[s].mean() for s in sets])
            p = (np.sum(pm >= om) + 1) / (n_perm + 1)
            return dict(matrix=mname, threshold=thr_label, score_cutoff=round(thr, 2), gene_set=label, n_genes=len(target), sites_per_promoter=round(om, 3), matched_background=round(pm.mean(), 3), fold=round(om / pm.mean(), 2) if pm.mean() > 0 else np.nan, permutation_p=round(p, 4), promoters_with_site=int((obs > 0).sum()), pct_with_site=round(100 * (obs > 0).mean(), 1), pct_background_with_site=round(100 * (bgc > 0).mean(), 1))
        r_all = test(IAP, 'IAP family (84 with promoter)'); results.append(r_all)
        # one gene per array, 200 random collapses -> median p
        ps = []; folds = []
        for _ in range(200):
            pick = {}
            for g in IAP:
                a = arrays.get(g, g) if isinstance(arrays.get(g), str) and arrays.get(g) == arrays.get(g) else g
                pick.setdefault(a, []).append(g)
            _ = [(rng.choice(v), rng.choice(v)) for v in pick.values()]   # unused draws, kept so that the random number sequence is that of the reported run
            chosen = {g: IAP[g] for g in [rng.choice(v) for v in pick.values()]}
            r = test(chosen, 'one gene per tandem array', n_perm=1000); ps.append(r['permutation_p']); folds.append(r['fold'])
        results.append(dict(matrix=mname, threshold=thr_label, score_cutoff=round(thr, 2), gene_set=f'one gene per tandem array ({len(pick)} arrays; median of 200 random collapses)', n_genes=len(pick), sites_per_promoter=np.nan, matched_background=np.nan, fold=round(float(np.median(folds)), 2), permutation_p=round(float(np.median(ps)), 4), promoters_with_site=np.nan, pct_with_site=np.nan, pct_background_with_site=np.nan))
        results.append(test({g: BGc[g] for g in caspases}, f'caspase genes (negative control)'))
        if 'primary threshold' in thr_label or thr_label == 'log2-odds >= 9':
            persite[mname] = {g: sites(IAP[g], L, thr) for g in IAP}
            # proximity: distance from site to start codon (sequence end) for IAP vs all background sites
            w = L.shape[0]
            d_iap = np.array([2000 - (p + w) for g in IAP for p in persite[mname][g]])
            d_bg = np.array([2000 - (p + w) for g in bg_ids for p in sites(BGc[g], L, thr)])
            tab = [[(d_iap <= 500).sum(), (d_iap > 500).sum()], [(d_bg <= 500).sum(), (d_bg > 500).sum()]]
            odds, pf = stats.fisher_exact(tab)
            results.append(dict(matrix=mname, threshold=thr_label, score_cutoff=round(thr, 2), gene_set='site proximity to start codon', n_genes=len(IAP), sites_per_promoter=np.nan, matched_background=np.nan, fold=np.nan, permutation_p=np.nan, promoters_with_site=np.nan, pct_with_site=np.nan, pct_background_with_site=np.nan,
                                note=f'IAP sites n={len(d_iap)}, median distance {np.median(d_iap):.0f} bp, {100*(d_iap<=250).mean():.1f}% within 250 bp, {100*(d_iap<=500).mean():.1f}% within 500 bp; background sites n={len(d_bg)}, median {np.median(d_bg):.0f} bp, {100*(d_bg<=250).mean():.1f}% / {100*(d_bg<=500).mean():.1f}%; Fisher (<=500 bp) odds ratio {odds:.2f}, p = {pf:.2g}; Mann-Whitney on distance p = {stats.mannwhitneyu(d_iap, d_bg).pvalue:.2g}'))
    print(mname, 'done', file=sys.stderr)
res = pd.DataFrame(results)
# ---- per-gene table and within-family relation to the 24 h response ----
rows = []
for g in fam:
    r = dict(geneID=g, tandem_array=arrays.get(g), promoter_available='yes' if g in IAP else 'no (strand unresolved)', GC=round(gc(IAP[g]), 3) if g in IAP else np.nan)
    for mname in USE:
        if g in IAP:
            L = pwm(MOT[USE[mname]]); w = L.shape[0]; ps = persite[mname][g]
            r[f'{mname}: sites (primary threshold)'] = len(ps); r[f'{mname}: nearest site (bp upstream)'] = (2000 - (max(ps) + w)) if ps else np.nan
    r['tested by edgeR'] = 'yes' if g in s1.index else 'no'
    r['log2FC 24 h compatible'] = round(float(s1.at[g, 'K_24h_log2FC_edgeR']), 3) if g in s1.index else np.nan
    r['consensus Down 24 h compatible'] = 'yes' if g in s1.index and s1.at[g, 'K_24h_edgeR'] == 'Down' and s1.at[g, 'K_24h_DESeq2'] == 'Down' else ''
    rows.append(r)
per = pd.DataFrame(rows)
t = per[(per.promoter_available == 'yes') & (per['tested by edgeR'] == 'yes')]
wf = []
for mname in USE:
    c = t[f'{mname}: sites (primary threshold)']; rho, p = stats.spearmanr(c, t['log2FC 24 h compatible'])
    a = t[c > 0]['log2FC 24 h compatible']; b = t[c == 0]['log2FC 24 h compatible']
    wf.append(dict(matrix=mname, n_genes=len(t), spearman_rho_sites_vs_log2FC24=round(rho, 3), p=round(p, 3), mean_log2FC_with_site=round(a.mean(), 3), n_with_site=len(a), mean_log2FC_without_site=round(b.mean(), 3), n_without=len(b), mannwhitney_p=round(stats.mannwhitneyu(a, b).pvalue, 3) if len(a) and len(b) else np.nan))
within = pd.DataFrame(wf)
res.to_csv(os.path.join(out_dir, 'kB_site_enrichment.csv'), index=False)
per.to_csv(os.path.join(out_dir, 'kB_sites_per_gene.csv'), index=False)
within.to_csv(os.path.join(out_dir, 'kB_sites_vs_response.csv'), index=False)
pd.set_option('display.width', 250); pd.set_option('display.max_colwidth', 400)
print(res.drop(columns=['note']).to_string()); print(res[res.note.notna()][['matrix', 'note']].to_string()); print(within.to_string())
