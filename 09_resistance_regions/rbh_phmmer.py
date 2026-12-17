#!/usr/bin/env python3
"""Reciprocal best hits between the proteins of a mapped resistance region of Biomphalaria glabrata and the proteome of
B. sudanica, with phmmer (Supplementary Table S9: regions LG5R, LG11L and BgSRR1).

Forward search: region proteins against all B. sudanica proteins. Reverse search: the B. sudanica best hits against
the whole B. glabrata proteome (iM line assembly, GCA_025434175.2). Best hit = highest bit score among hits with
E < 1e-5. A B. sudanica gene is the reciprocal best hit of a region protein when the reverse search returns that
protein. The coverage of both proteins by the best-scoring domain alignment is reported.

Usage: rbh_phmmer.py region_proteins.faa Bsudanica_proteins.faa Bglabrata_iM_proteins.faa output.tsv
  region_proteins.faa   FASTA of the proteins annotated in the region; the description of each sequence must begin
                        with the region name and the locus tag (">protein_id REGION LOCUS_TAG product ...")
Requires Python 3 with pyhmmer (the results in the manuscript were obtained with pyhmmer 0.12.3)."""
import pyhmmer, sys, collections
from pyhmmer.easel import SequenceFile, Alphabet, DigitalSequenceBlock
alph = Alphabet.amino()
def nm(x): return x.decode() if isinstance(x, bytes) else x
def load(f):
    with SequenceFile(f, digital=True, alphabet=alph) as sf: return sf.read_block()
region_fa, bsud_fa, glabrata_fa, out_file = sys.argv[1:5]
region = load(region_fa); bsud = load(bsud_fa); zhong = load(glabrata_fa)
print('loaded', len(region), len(bsud), len(zhong), file=sys.stderr)
rlen = {nm(s.name): len(s) for s in region}; blen = {nm(s.name): len(s) for s in bsud}; zlen = {nm(s.name): len(s) for s in zhong}
rdesc = {nm(s.name): nm(s.description) for s in region}

def best_hits(queries, targets, tlen):
    out = {}
    for top in pyhmmer.hmmer.phmmer(queries, targets, cpus=4, E=1e-5):
        q = nm(top.query.name); best = None
        for hit in top:
            if hit.evalue > 1e-5: continue
            if best is None or hit.score > best[1]:
                # coverage from the best domain
                d = max(hit.domains, key=lambda d: d.score)
                qcov = (d.alignment.hmm_to - d.alignment.hmm_from + 1) / len(top.query)
                tcov = (d.alignment.target_to - d.alignment.target_from + 1) / tlen[nm(hit.name)]
                best = (nm(hit.name), hit.score, hit.evalue, qcov, tcov)
        out[q] = best
    return out

fwd = best_hits(region, bsud, blen)
print('forward done', sum(1 for v in fwd.values() if v), file=sys.stderr)
hit_names = sorted({v[0] for v in fwd.values() if v})
bsub = DigitalSequenceBlock(alph, [s for s in bsud if nm(s.name) in hit_names])
rev = best_hits(bsub, zhong, zlen)
print('reverse done', file=sys.stderr)
with open(out_file, 'w') as fh:
    fh.write('Bglabrata_protein\tregion\tlocus_tag\tproduct\tBglabrata_length\tbest_Bsudanica_gene\tBsudanica_length\tbits\tevalue\tqcov\ttcov\treverse_best_Bglabrata_protein\treverse_bits\treciprocal\n')
    for s in region:
        q = nm(s.name); parts = rdesc[q].split(' ', 2); reg, tag = parts[0], parts[1]; prod = parts[2] if len(parts) > 2 else ''
        b = fwd.get(q)
        if not b: fh.write(f'{q}\t{reg}\t{tag}\t{prod}\t{rlen[q]}\t-\t\t\t\t\t\t\t\tno_hit\n'); continue
        r = rev.get(b[0]); recip = 'yes' if r and r[0] == q else 'no'
        fh.write(f'{q}\t{reg}\t{tag}\t{prod}\t{rlen[q]}\t{b[0]}\t{blen[b[0]]}\t{b[1]:.1f}\t{b[2]:.1e}\t{b[3]:.2f}\t{b[4]:.2f}\t{r[0] if r else "-"}\t{r[1] if r else 0:.1f}\t{recip}\n')
print('written', out_file, file=sys.stderr)
