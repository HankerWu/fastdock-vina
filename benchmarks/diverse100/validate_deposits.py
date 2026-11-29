"""Annotate a frozen release with independently archived wwPDB ligand validation statistics."""
import argparse
import csv
import gzip
import hashlib
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from acquire import get

METRICS = ('rscc','rsr','EDIAm','OPIA','avgoccu','owab','NatomsEDS','mogul_bonds_rmsz','mogul_angles_rmsz')

def extract(source,cache):
    code=source['pdb'].lower()
    addr=source['deposition_ligand_id']
    row={'target':source['target'],'pdb':source['pdb'],'component':source['component'],
         'author_chain':addr[4],'author_residue':addr[5:9].strip(),'insertion_code':addr[9].strip(),
         'source_url':f'https://files.rcsb.org/pub/pdb/validation_reports/{code[1:3]}/{code}/{code}_validation.xml.gz',
         'compressed_sha256':'','status':'','reason':'',**dict.fromkeys(METRICS,'')}
    try:
        path=get(cache,code+'_validation.xml.gz',row['source_url'])
        data=path.read_bytes();row['compressed_sha256']=hashlib.sha256(data).hexdigest()
        doc=ET.fromstring(gzip.decompress(data))
        names={'model':'1','chain':row['author_chain'],'resname':row['component'],'resnum':row['author_residue'],'icode':row['insertion_code'],'altcode':''}
        found=[g for g in doc.iter('ModelledSubgroup') if all(g.get(k,'').strip()==v for k,v in names.items())]
        if len(found)!=1: raise ValueError(f'{len(found)} exact model/chain/residue/component/altloc matches')
        for col in METRICS:row[col]=found[0].get(col,'')
        row['status']='with_RSCC' if row['rscc'] else 'mapped_without_RSCC'
    except Exception as ex:
        row['status']='unavailable';row['reason']=str(ex).split('\n')[0]
    return row

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--release',type=Path,required=True);p.add_argument('--cache',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True);p.add_argument('--workers',type=int,default=12)
    a=p.parse_args();a.cache.mkdir(exist_ok=True,parents=True)
    with (a.release/'complexes.csv').open() as f: entries=list(csv.DictReader(f))
    with ThreadPoolExecutor(a.workers) as ex: rows=list(ex.map(lambda s:extract(s,a.cache),entries))
    with a.out.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
