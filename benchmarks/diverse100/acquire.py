"""Download human structures by resolution, without using docking outcomes."""
import argparse
import concurrent.futures
import gzip
import hashlib
import json
import os
import threading
import time
import urllib.request
from pathlib import Path

from roster import DEFAULT_ROSTER, add_roster_argument, read_roster

HERE = Path(__file__).resolve().parent

def get(cache, name, url):
    path = cache / name
    if path.is_file():
        return path
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "fastdock-benchmark/1.0"})
            with urllib.request.urlopen(req, timeout=30) as r:
                data = r.read()
            if not data:
                raise ValueError("empty HTTP response")
            tmp = path.with_suffix(f".{os.getpid()}.{threading.get_ident()}.part")
            tmp.write_bytes(data)
            tmp.replace(path)
            return path
        except Exception:
            if attempt == 2:
                raise
            time.sleep(0.4 * (attempt + 1))

def read_entries(row, cache):
    acc = row['uniprot']
    url = 'https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/' + acc
    source = get(cache, acc + '.json', url)
    entries = json.loads(source.read_text())[acc]
    candidates = []
    for e in entries:
        if str(e.get('tax_id')) != '9606' or not e.get('resolution'):
            continue
        method = e.get('experimental_method', '').upper()
        if method != 'X-RAY DIFFRACTION' and 'ELECTRON MICROSCOPY' not in method:
            continue
        if float(e['resolution']) > 3.3 or int(e['unp_end'])-int(e['unp_start']) < 45:
            continue
        candidates.append((float(e['resolution']), -e['coverage'], e['pdb_id'].upper(), e['chain_id'], method))
    selected = {}
    for resolution, neg_coverage, pdb, chain, method in sorted(candidates):
        selected.setdefault(pdb, dict(**row, pdb=pdb, chain=chain, resolution=resolution, method=method))
    return list(selected.values())

def run(args):
    cache, out = args.cache, args.out
    cache.mkdir(parents=True, exist_ok=True)
    out.mkdir(parents=True, exist_ok=True)
    roster = read_roster(getattr(args, 'roster', DEFAULT_ROSTER))
    failures, groups = [], []
    with concurrent.futures.ThreadPoolExecutor(args.workers) as pool:
        futures = {pool.submit(read_entries, r, cache): r for r in roster}
        for f in concurrent.futures.as_completed(futures):
            r = futures[f]
            try:
                rows = f.result()
                if not rows:
                    raise ValueError("no eligible structure (method, resolution, mapping)")
                groups.extend(rows[:args.depth])
            except Exception as ex:
                failures.append({**r, 'stage':'candidate_listing','reason':str(ex)})
        (out/'candidates.json').write_text(json.dumps(sorted(groups,key=lambda r:(r['uniprot'],r['resolution'],r['pdb'])),indent=1)+'\n')
        def fetch(r):
            pdb = r['pdb']
            path = get(cache,pdb+'.pdb.gz','https://files.rcsb.org/download/'+pdb+'.pdb.gz')
            content = gzip.decompress(path.read_bytes())
            if not content.startswith(b'HEADER') or b'\nATOM  ' not in content:
                raise ValueError("invalid or absent PDB ATOM coordinates")
        futures = {pool.submit(fetch, r): r for r in groups}
        for f in concurrent.futures.as_completed(futures):
            try: f.result()
            except Exception as ex: failures.append({**futures[f], 'stage':'structure_download','reason':str(ex)})
    (out/'acquisition_failures.json').write_text(json.dumps(sorted(failures,key=lambda r:(r['target'],r.get('pdb',''))),indent=1)+'\n')

if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cache',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--depth',type=int,default=5)
    p.add_argument('--workers',type=int,default=12)
    add_roster_argument(p)
    run(p.parse_args())
