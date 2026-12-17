#!/usr/bin/env python3
"""Reduce each list of enriched GO terms with REVIGO (http://revigo.irb.hr), through its job interface:
    POST /StartJob                              -> {"jobid": N}
    GET  /QueryJob?jobid=N&type=jstatus         -> poll until running == 0
    GET  /QueryJob?jobid=N&namespace=X&type=table
Settings: similarity cutoff 0.7 (REVIGO "Medium"), SimRel, p-values supplied, whole UniProt as the reference set
(REVIGO offers no mollusc), obsolete terms removed. Requests are retried when the server is busy, and result files
already present are skipped unless --force is given.

Usage: run_revigo.py <folder with <list>_<BP|MF|CC>.tsv from GO_enrichment_topGO.R> <output_folder>
           [--ontology BP,MF] [--cutoff 0.7] [--force]
Output: <output_folder>/<list>_<ontology>_revigo.tsv (REVIGO table; representative terms have no value in the
last column)
Requires Python 3 (standard library only) and access to the REVIGO server."""
import json, os, sys, time, argparse, csv, urllib.request, urllib.parse, urllib.error

BASE = 'http://revigo.irb.hr'
NS = {'BP': '1', 'CC': '2', 'MF': '3'}
UA = {'User-Agent': 'Mozilla/5.0 (revigo batch script)'}


def _req(path, data=None, tries=6):
    """GET or POST with retry/backoff. Returns body text, or raises."""
    last = None
    for i in range(tries):
        try:
            if data is None:
                req = urllib.request.Request(BASE + path, headers=UA)
            else:
                body = urllib.parse.urlencode(data).encode()
                req = urllib.request.Request(
                    BASE + path, data=body,
                    headers={**UA, 'Content-Type': 'application/x-www-form-urlencoded'})
            with urllib.request.urlopen(req, timeout=180) as r:
                return r.read().decode('utf-8', 'replace')
        except urllib.error.HTTPError as e:
            last = f'HTTP {e.code}'
            if e.code not in (429, 500, 502, 503, 504):
                raise
        except Exception as e:
            last = str(e)
        wait = min(60, 5 * (2 ** i))
        print(f'      server busy ({last}), retrying in {wait}s  [{i+1}/{tries}]', flush=True)
        time.sleep(wait)
    raise RuntimeError(f'gave up after {tries} attempts: {last}')



def run_one(path, ontology, dest, cutoff):
    with open(path) as fh:
        go_list = '\n'.join(f"{r['GO.ID']} {r['P_Value']}" for r in csv.DictReader(fh, delimiter='\t'))
    if not go_list: return 'empty'
    job = json.loads(_req('/StartJob', {'goList': go_list, 'cutoff': str(cutoff), 'valueType': 'pvalue', 'speciesTaxon': '0',
                                        'measure': 'SIMREL', 'removeObsolete': 'true'}))
    jobid = job.get('jobid')
    if not jobid: return 'error'
    for _ in range(180):
        time.sleep(1)
        try:
            if str(json.loads(_req(f'/QueryJob?jobid={jobid}&type=jstatus')).get('running', '1')) == '0': break
        except Exception:
            continue
    else:
        return 'error'
    tsv = _req(f'/QueryJob?jobid={jobid}&namespace={NS[ontology]}&type=table')
    if not tsv.strip() or 'no data' in tsv[:200].lower(): return 'empty'
    open(dest, 'w').write(tsv)
    return 'ok'


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('go_dir'); ap.add_argument('out_dir')
    ap.add_argument('--cutoff', default='0.7'); ap.add_argument('--ontology', default='BP,MF'); ap.add_argument('--force', action='store_true')
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    tally = {}
    for ont in [o.strip().upper() for o in a.ontology.split(',') if o.strip()]:
        for f in sorted(f for f in os.listdir(a.go_dir) if f.endswith(f'_{ont}.tsv')):
            dest = os.path.join(a.out_dir, f[:-4] + '_revigo.tsv')
            if os.path.exists(dest) and not a.force: status = 'skipped'
            else:
                try: status = run_one(os.path.join(a.go_dir, f), ont, dest, a.cutoff)
                except Exception as e: status = 'error'; print(f'  {f}: {e}')
                time.sleep(2)
            tally[status] = tally.get(status, 0) + 1; print(f'  {f:<34} {status}')
    print('  '.join(f'{k}={v}' for k, v in sorted(tally.items())))
    if tally.get('error'): print('Some lists failed; run the script again later (completed lists are skipped).')


if __name__ == '__main__':
    main()
