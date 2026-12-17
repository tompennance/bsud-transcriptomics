#!/usr/bin/env python3
"""Reciprocal best hit orthology with one rule, applied the same way everywhere.

Every per-study sheet of Supplementary Table S13 is tiered by this rule.

THE RULE ("Rule B", coverage on both sides)
-------------------------------------------
A pair (X, Y) is evaluated from the forward BLAST (X as query against Y's
proteome) and the reverse BLAST (Y as query against X's proteome).

  reciprocal   X's best hit is Y and Y's best hit is X (by bitscore)
  pident       identity of the best-scoring X->Y HSP
  cov_X        fraction of X covered by the union of all X->Y HSP intervals
  cov_Y        fraction of Y covered by the same HSPs, on the subject side

  reciprocal and pident >= 85 and cov_X >= 70 and cov_Y >= 70
                                   -> Confirmed ortholog (RBH)
  reciprocal and pident >= 70      -> Confirmed ortholog (RBH, divergent)
  reciprocal and 30 <= pident < 70 -> Potential paralog
  pident < 30                      -> No reliable match (<30% identity)
  not reciprocal, pident >= 85 and both coverages >= 70
                                   -> Likely ortholog (one-way best hit only)
  not reciprocal, otherwise        -> Potential paralog
  no X->Y HSP at all               -> No hit (E > 1e-5)

Coverage uses the aligned span, not BLAST's alignment length, which counts
gap columns and can exceed the protein length. Intervals from multiple HSPs
of the same pair are merged, so a protein matched in two pieces is credited
with both.

Why both sides. A reciprocal pair at 95% identity over 40% of X is usually a
shared domain. Requiring 70% of X alone misses the mirror case where X is a
fragment of Y; requiring both catches it.

INPUT
-----
BLAST tabular output, either the 12 standard columns or the 12 standard
columns followed by qlen and slen. When lengths are absent they are read from
length tables (two columns: id, length) produced from the proteome FASTA with:

  awk '/^>/{if(id)print id"\\t"n; id=substr($1,2); n=0; next}{n+=length($0)}
       END{if(id)print id"\\t"n}' proteome.fasta > lengths.tsv

Identifiers are normalised by stripping NCBI "ref|...|" wrappers. A key
function may be supplied to map, for example, "BgiM34259|KAK6959524.1" to
"BgiM34259" so BLAST ids meet the ids used in a results table.

USAGE
-----
As a library:
    from rbh_tier_ruleB import RBH
    r = RBH(fwd='x_vs_y.tsv', rev='y_vs_x.tsv',
            qlen_x='x_lengths.tsv', qlen_y='y_lengths.tsv')
    r.evaluate('BSUD.3520', 'XP_013074587.1')   -> dict
    r.table()                                   -> full RBH table (X-centric)

Command line, to write the full table:
    python3 rbh_tier_ruleB.py --fwd x_vs_y.tsv --rev y_vs_x.tsv \\
        --xlen x_lengths.tsv --ylen y_lengths.tsv --out x_y_RBH_ruleB.tsv
"""

import argparse
import csv
import re
import sys
from collections import defaultdict

T_RBH = 'Confirmed ortholog (RBH)'
T_DIV = 'Confirmed ortholog (RBH, divergent)'
T_ONE = 'Likely ortholog (one-way best hit only)'
T_PAR = 'Potential paralog (homologous, not confirmed ortholog)'
T_NON = 'No reliable match (<30% identity)'
T_NOHIT = 'No hit (E > 1e-5)'

ID_TOP, ID_DIV, ID_FLOOR, COV = 85.0, 70.0, 30.0, 70.0

_REF = re.compile(r'^(?:ref|gb|emb|dbj|sp|tr)\|([^|]+)\|?$')


def norm(s):
    m = _REF.match(s)
    return m.group(1) if m else s


def tier(pident, cov_x, cov_y, reciprocal):
    if pident is None:
        return T_NOHIT
    covok = (cov_x is not None and cov_y is not None
             and cov_x >= COV and cov_y >= COV)
    if reciprocal:
        if pident >= ID_TOP and covok:
            return T_RBH
        if pident >= ID_DIV:
            return T_DIV
        return T_PAR if pident >= ID_FLOOR else T_NON
    if pident < ID_FLOOR:
        return T_NON
    if pident >= ID_TOP and covok:
        return T_ONE
    return T_PAR


def read_lengths(path, key=norm):
    out = {}
    if not path:
        return out
    with open(path) as fh:
        for line in fh:
            p = line.rstrip('\n').split('\t')
            if len(p) >= 2 and p[1].strip():
                out[key(p[0])] = int(p[1])
    return out


def _union_len(intervals):
    total, cur_s, cur_e = 0, None, None
    for s, e in sorted(intervals):
        if cur_e is None or s > cur_e + 1:
            if cur_e is not None:
                total += cur_e - cur_s + 1
            cur_s, cur_e = s, e
        else:
            cur_e = max(cur_e, e)
    if cur_e is not None:
        total += cur_e - cur_s + 1
    return total


class Direction:
    """One BLAST direction: query -> subject, aggregated per (q, s) pair."""

    def __init__(self, path, qlens, slens, qkey=norm, skey=norm):
        self.pairs = {}          # (q, s) -> dict
        self.best = {}           # q -> s with max bitscore
        self.qlens, self.slens = qlens, slens
        best_score = {}
        with open(path) as fh:
            for line in fh:
                f = line.rstrip('\n').split('\t')
                if len(f) < 12:
                    continue
                q, s = qkey(f[0]), skey(f[1])
                pid, bits, ev = float(f[2]), float(f[11]), float(f[10])
                qs, qe, ss, se = (int(f[6]), int(f[7]), int(f[8]), int(f[9]))
                qlen = int(f[12]) if len(f) >= 14 else qlens.get(q)
                slen = int(f[13]) if len(f) >= 14 else slens.get(s)
                d = self.pairs.get((q, s))
                if d is None:
                    d = self.pairs[(q, s)] = dict(
                        pident=pid, bitscore=bits, evalue=ev,
                        qlen=qlen, slen=slen, qiv=[], siv=[])
                elif bits > d['bitscore']:
                    d.update(pident=pid, bitscore=bits, evalue=ev)
                d['qiv'].append((min(qs, qe), max(qs, qe)))
                d['siv'].append((min(ss, se), max(ss, se)))
                if bits > best_score.get(q, -1):
                    best_score[q] = bits
                    self.best[q] = s
        for d in self.pairs.values():
            d['cov_q'] = (round(100.0 * _union_len(d['qiv']) / d['qlen'], 2)
                          if d['qlen'] else None)
            d['cov_s'] = (round(100.0 * _union_len(d['siv']) / d['slen'], 2)
                          if d['slen'] else None)
            del d['qiv'], d['siv']


class RBH:
    def __init__(self, fwd, rev, qlen_x=None, qlen_y=None,
                 xkey=norm, ykey=norm):
        lx, ly = read_lengths(qlen_x, xkey), read_lengths(qlen_y, ykey)
        self.fwd = Direction(fwd, lx, ly, qkey=xkey, skey=ykey)   # X -> Y
        self.rev = Direction(rev, ly, lx, qkey=ykey, skey=xkey)   # Y -> X

    def evaluate(self, x, y):
        """Everything Rule B needs for the pair (x, y), x in the X proteome."""
        f = self.fwd.pairs.get((x, y))
        r = self.rev.pairs.get((y, x))
        x_best, y_best = self.fwd.best.get(x), self.rev.best.get(y)
        reciprocal = (x_best == y) and (y_best == x)
        out = dict(X=x, Y=y, X_best_hit=x_best, Y_best_hit=y_best,
                   Reciprocal_Best_Hit='Yes' if reciprocal else 'No',
                   Forward_PercentIdentity=f['pident'] if f else None,
                   Forward_Bitscore=f['bitscore'] if f else None,
                   Forward_Evalue=f['evalue'] if f else None,
                   Coverage_X_pct=f['cov_q'] if f else None,
                   Coverage_Y_pct=f['cov_s'] if f else None,
                   Reverse_PercentIdentity=r['pident'] if r else None)
        out['Ortholog_Tier'] = tier(out['Forward_PercentIdentity'],
                                    out['Coverage_X_pct'],
                                    out['Coverage_Y_pct'], reciprocal)
        if not reciprocal:
            if x_best is None:
                out['Why_not_reciprocal'] = 'X has no hit in Y proteome'
            elif x_best != y:
                out['Why_not_reciprocal'] = f'X best-hits {x_best}, not Y'
            elif y_best is None:
                out['Why_not_reciprocal'] = 'Y has no hit in X proteome'
            else:
                out['Why_not_reciprocal'] = f'Y best-hits {y_best}, not X'
        else:
            out['Why_not_reciprocal'] = ''
        return out

    def table(self):
        """X-centric table: every X with a forward hit, paired with its best Y."""
        return [self.evaluate(x, y) for x, y in sorted(self.fwd.best.items())]


FIELDS = ['X', 'Y', 'Reciprocal_Best_Hit', 'Forward_PercentIdentity',
          'Coverage_X_pct', 'Coverage_Y_pct', 'Forward_Bitscore',
          'Forward_Evalue', 'Reverse_PercentIdentity', 'X_best_hit',
          'Y_best_hit', 'Why_not_reciprocal', 'Ortholog_Tier']


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--fwd', required=True, help='X as query vs Y proteome')
    ap.add_argument('--rev', required=True, help='Y as query vs X proteome')
    ap.add_argument('--xlen', help='length table for X proteome')
    ap.add_argument('--ylen', help='length table for Y proteome')
    ap.add_argument('--out', required=True)
    ap.add_argument('--xname', default='X')
    ap.add_argument('--yname', default='Y')
    a = ap.parse_args(argv)
    r = RBH(a.fwd, a.rev, a.xlen, a.ylen)
    rows = r.table()
    with open(a.out, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, delimiter='\t',
                           lineterminator='\n', extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)
    n = len(rows)
    from collections import Counter
    c = Counter(x['Ortholog_Tier'] for x in rows)
    print(f'{a.out}: {n} {a.xname} proteins with a hit in {a.yname}')
    for t, k in c.most_common():
        print(f'  {k:6d}  {t}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
