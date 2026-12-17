"""Supplementary Figure S1 (one US Letter page, 8.5 x 11 in): division of reads between the two gene models of a candidate
allele pair in each snail of the 72-hour compatible group (linkage group 9: BSUD.19833 / BSUD.9408; linkage group 1:
BSUD.11031 / BSUD.2878), with the number of schistosome reads in each snail.
Data: Supplementary Table S6, sheet Genotypes_100_snails.
Usage: make_figure_S1.py Table_S6.xlsx out_prefix   (writes out_prefix.pdf and out_prefix.png)"""
import sys, textwrap, openpyxl, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Patch
src, prefix = sys.argv[1:3]
ws = openpyxl.load_workbook(src, read_only=True)['Genotypes_100_snails']; R = list(ws.iter_rows(values_only=True)); h = list(R[0])
col = lambda s: next(i for i, x in enumerate(h) if x.startswith(s))
iA, iB, iC, iD = col('LG9: reads counted as BSUD.19833'), col('LG9: reads counted as BSUD.9408'), col('LG1: reads counted as BSUD.11031'), col('LG1: reads counted as BSUD.2878')
g9, g1, iR = h.index('LG9 genotype'), col('LG1 genotype at BSUD.11031'), col('Schistosome reads')
S = [dict(id=r[0], grp=r[1], a=r[iA], b=r[iB], c=r[iC], d=r[iD], g9=r[g9], g1=r[g1], reads=int(r[iR])) for r in R[1:] if r[0] and '72 h' in r[1] and r[1].startswith('Compatible')]
for s in S: s['fa'] = s['a'] / (s['a'] + s['b']); s['fc'] = s['c'] / (s['c'] + s['d'])
res = sorted([s for s in S if 'resisting' in s['grp']], key=lambda s: s['fa']); inf = sorted([s for s in S if 'infected' in s['grp']], key=lambda s: s['fa'])
assert (len(res), len(inf)) == (6, 12)
BLUE, ORANGE, GREEN, AMBER, GREY = '#2B78D6', '#EC6935', '#1DB07A', '#EDA208', '#6B6B6B'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'pdf.fonttype': 42})
fig = plt.figure(figsize=(8.5, 11)); x_res = list(range(6)); x_inf = [7.2 + i for i in range(12)]; XL = (-0.7, 18.9); AX = 0.105; AW = 0.835; H = 0.13
n = lambda grp, k, v: sum(s[k] == v for s in grp)
def style(ax):
    ax.set_xlim(*XL); ax.set_xticks([])
    for sp in ('top', 'right', 'bottom'): ax.spines[sp].set_visible(False)
    ax.spines['left'].set_color('#999999'); ax.tick_params(axis='y', color='#999999', labelcolor='#444444')
def shares(y0, key, lo, hi, gkey, title, labels, counts):
    ax = fig.add_axes([AX, y0, AW, H]); style(ax)
    for xs, grp in ((x_res, res), (x_inf, inf)):
        ax.bar(xs, [s[key] * 100 for s in grp], width=0.76, color=lo, edgecolor='white', linewidth=0.6)
        ax.bar(xs, [(1 - s[key]) * 100 for s in grp], bottom=[s[key] * 100 for s in grp], width=0.76, color=hi, edgecolor='white', linewidth=0.6)
        for x, s in zip(xs, grp): ax.text(x, -7, s[gkey], ha='center', va='top', fontsize=8.5)
    ax.set_ylim(0, 100); ax.set_yticks([0, 50, 100]); ax.set_yticklabels(['0%', '50%', '100%'])
    ax.text(-0.75, -7, 'genotype', ha='right', va='top', fontsize=8, color='#444444')
    fig.text(AX, y0 + H + 0.058, title, fontsize=10, fontweight='bold', va='bottom')
    fig.legend(handles=[Patch(color=lo, label=labels[0]), Patch(color=hi, label=labels[1])], loc='lower left', bbox_to_anchor=(AX - 0.012, y0 + H + 0.027), frameon=False, fontsize=8.5, ncol=2, columnspacing=1.6, handlelength=1.3)
    fig.text(AX + AW, y0 + H + 0.059, counts, fontsize=8.5, ha='right', va='bottom', color='#333333')
    return ax
ax1 = shares(0.720, 'fa', BLUE, ORANGE, 'g9', 'Linkage group 9: BSUD.19833 / BSUD.9408', ('reads counted as BSUD.19833 (allele A)', 'reads counted as BSUD.9408 (allele B)'),
             f"Resisting: {n(res,'g9','BB')} BB, {n(res,'g9','AB')} AB.  Infected: {n(inf,'g9','BB')} BB, {n(inf,'g9','AB')} AB, {n(inf,'g9','AA')} AA.")
ax2 = shares(0.478, 'fc', GREEN, AMBER, 'g1', 'Linkage group 1: BSUD.11031 / BSUD.2878', ('reads counted as BSUD.11031 (haplotype C)', 'reads counted as BSUD.2878 (haplotype D)'),
             f"Resisting: {n(res,'g1','CC')} CC, {n(res,'g1','CD')} CD.  Infected: {n(inf,'g1','CC')} CC, {n(inf,'g1','CD')} CD, {n(inf,'g1','DD')} DD.")
for ax in (ax1,):
    ax.text(2.5, 104, 'Resisting snails (6)', ha='center', va='bottom', fontsize=9.5, fontweight='bold'); ax.text(12.7, 104, 'Infected snails (12)', ha='center', va='bottom', fontsize=9.5, fontweight='bold')
Y3 = 0.258; ax3 = fig.add_axes([AX, Y3, AW, H]); style(ax3)
top = max(s['reads'] for s in S)
for xs, grp in ((x_res, res), (x_inf, inf)):
    ax3.bar(xs, [s['reads'] for s in grp], width=0.76, color=GREY, edgecolor='white', linewidth=0.6)
    for x, s in zip(xs, grp):
        ax3.text(x, s['reads'] + top * 0.025, f"{s['reads']:,}", ha='center', va='bottom', fontsize=7.5)
        ax3.text(x, -top * 0.05, s['id'], ha='right', va='top', fontsize=7.5, rotation=45, rotation_mode='anchor', color='#333333')
ax3.set_ylim(0, top * 1.14); ax3.set_yticks([0, 1000, 2000]); ax3.set_yticklabels(['0', '1,000', '2,000'])
fig.text(AX, Y3 + H + 0.022, 'Schistosome reads in each snail', fontsize=10, fontweight='bold', va='bottom')
fig.text(AX + AW, Y3 + H + 0.023, 'Snails are in the same order in all three panels.', fontsize=8.5, ha='right', va='bottom', color='#333333')
fig.text(AX, 0.957, 'Supplementary Figure S1', fontsize=12, fontweight='bold', va='bottom')
CAP = ('Supplementary Figure S1. The two regions with allelic variation that differed in frequency between infected and resisting snails. '
       'The share of reads counted under each annotated allele at the linkage group 9 gene (BSUD.19833 and BSUD.9408) and at one gene pair of linkage group 1 (BSUD.11031 and BSUD.2878) '
       'in every snail of the 72-hour compatible group, with infected and resisting snails distinguished, and the number of schistosome reads in each snail. '
       'Each bar is one snail. Genotypes are those of Supplementary Table S6.')
fig.text(AX, 0.172, '\n'.join(textwrap.wrap(CAP, 104)), fontsize=9, va='top', linespacing=1.35)
fig.savefig(prefix + '.pdf'); fig.savefig(prefix + '.png', dpi=300)
print('reads', [(s['id'], s['reads']) for s in res + inf])
