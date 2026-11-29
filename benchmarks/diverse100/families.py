"""Capture UniProt primary gene and Pfam family evidence for the target roster."""
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
from acquire import get
from roster import DEFAULT_ROSTER, add_roster_argument, read_roster

def annotate(cache,r):
    uid=r['uniprot']
    path=get(cache,uid+'.uniprot.json','https://rest.uniprot.org/uniprotkb/'+uid+'.json')
    obj=json.loads(path.read_text())
    if obj['primaryAccession']!=uid or obj['organism']['taxonId']!=9606: raise ValueError(uid+' fails human accession mapping')
    genes={v['value'] for g in obj.get('genes',[]) for k,items in g.items() for v in (items if isinstance(items,list) else [items]) if 'value' in v}
    if r['target'] not in genes: raise ValueError(uid+' gene mismatch: '+str(genes))
    return dict(gene=r['target'], pfam=sorted(x['id'] for x in obj['uniProtKBCrossReferences'] if x['database']=='Pfam'),sequence=obj['sequence']['value'])

def all_annotations(cache, roster=DEFAULT_ROSTER):
    rows=read_roster(roster)
    def one(r):
        try: return r['uniprot'],annotate(cache,r)
        except Exception as ex: return r['uniprot'],dict(error=str(ex))
    with ThreadPoolExecutor(14) as pool: return dict(pool.map(one,rows))

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cache',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    add_roster_argument(p)
    a=p.parse_args(); a.out.write_text(json.dumps(all_annotations(a.cache,a.roster),sort_keys=True)+'\n')
