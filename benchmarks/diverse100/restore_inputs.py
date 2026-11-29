"""Rebuild exactly the frozen structural inputs without repeating selection or docking."""
import argparse
import concurrent.futures
import csv
import json
from pathlib import Path
import numpy as np

from acquire import get
from prepare import one, sha, dump

def rebuild(entry):
    row,cache,out=entry
    for k, filename,url in [('pdb_sha256',row['pdb']+'.pdb.gz','https://files.rcsb.org/download/'+row['pdb']+'.pdb.gz'),('ccd_sha256',row['component']+'.cif','https://files.rcsb.org/ligands/download/'+row['component']+'.cif')]:
        path=get(cache,filename,url)
        if sha(path)!=row[k]: raise ValueError('source checksum changed: '+filename)
    m=one({k:row[k] for k in ('target','uniprot','family','pdb','chain','method')}|{'resolution':float(row['resolution']),'frozen_component':row['component']},cache,out,set())
    if any(m[k]!=row[k] for k in ('receptor_sha256','ligand_sha256','component')):
        raise ValueError('repreparation mismatch '+row['pdb'])

def main(a):
    a.cache.mkdir(exist_ok=True,parents=True);a.out.mkdir(exist_ok=True,parents=True)
    rows=list(csv.DictReader((a.freeze/'sources.csv').open()))
    with concurrent.futures.ProcessPoolExecutor(a.workers) as ex: list(ex.map(rebuild,((r,a.cache,a.out) for r in rows)))
    aligns=json.loads((a.freeze/'alignments.json').read_text())
    (a.out/'references').mkdir(exist_ok=True)
    for k,t in aligns.items():
        gene,pdb,receiver=k.split('_')
        ref=json.loads((a.out/'complexes'/gene/pdb/'reference.json').read_text())
        ref['references']=(np.asarray(ref['references'])@t['rotation']+t['translation']).tolist()
        dump(a.out/'references'/(k+'.json'),ref)
    inventory=json.loads((a.freeze/'inventory.json').read_text())
    failures=[k for k,v in inventory.items() if sha(a.out/k)!=v]
    if failures: raise ValueError('frozen byte check failed: '+','.join(failures))
    print('verified',len(inventory),'files',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--freeze',type=Path,required=True);p.add_argument('--cache',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True);p.add_argument('--workers',type=int,default=4)
    main(p.parse_args())
