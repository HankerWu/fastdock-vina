"""Scan the pre-round tracked evidence tree, including table names and PDB references."""
import argparse
import csv
import json
import re
import subprocess
from pathlib import Path
from acquire import HERE
BASE='2df3bd8bd78c81937a7a45ef9fbb1cfeeb7d47d6'

def audit(repo, candidates):
    roster=list(csv.DictReader((HERE/'target_roster.tsv').open(),delimiter='\t'))
    tokens={r[k].upper():r['target'] for r in roster for k in ['target','uniprot']}
    for r in candidates:
        if not r['pdb'].isdigit():
            tokens[r['pdb']]=r['target']
    # Gene AR is a common domain term. Only exact-case matches and curated names count.
    aliases={'ANDROGEN RECEPTOR':'AR','BETA2-ADRENERGIC':'ADRB2','BETA-2 ADRENERGIC':'ADRB2','RETINOL-BINDING PROTEIN':'RBP4','THROMBIN':'F2','FACTOR XA':'F10','ACETYLCHOLINESTERASE':'ACHE','CARBONIC ANHYDRASE II':'CA2','CARBONIC ANHYDRASE 2':'CA2','ALDOSE REDUCTASE':'AKR1B1','PROLYL ISOMERASE PIN1':'PIN1','THERMOLYSIN':'THERMOLYSIN'}
    tokens.update(aliases)
    pat=re.compile(r'(?<![A-Z0-9])(?:'+'|'.join(map(re.escape,sorted(tokens,key=len,reverse=True)))+r')(?![A-Z0-9])')
    names=subprocess.check_output(['git','-C',str(repo),'ls-tree','-r','--name-only',BASE,'--','benchmarks','docs']).decode().splitlines()
    chosen=[n for n in names if Path(n).suffix.lower() in {'.md','.tsv','.csv','.json','.py','.txt','.yml'}]
    found={r['target']:set() for r in roster}
    proc=subprocess.Popen(['git','-C',str(repo),'cat-file','--batch'],stdin=subprocess.PIPE,stdout=subprocess.PIPE)
    for n in chosen:
        proc.stdin.write((BASE+':'+n+'\n').encode());proc.stdin.flush()
        head=proc.stdout.readline().split(); size=int(head[2]); data=proc.stdout.read(size);proc.stdout.read(1)
        if len(data)>6_000_000: continue
        # Evidence from one match per file is sufficient to label exposure.
        for token in set(pat.findall(n.upper()+'\n'+data.decode(errors='replace').upper())):
            target=tokens[token]
            if target in found and len(found[target])<12: found[target].add((token,n))
    proc.stdin.close();proc.wait()
    return {'base':BASE,'scope':'tracked first-party benchmark/docs text only, explicit symbol/accession/candidate PDB or aliases; historical positives conservative; negatives provisional',
            'targets':{k:sorted(v) for k,v in found.items()}}
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('repo',type=Path);p.add_argument('candidates',type=Path);p.add_argument('out',type=Path)
    a=p.parse_args();a.out.write_text(json.dumps(audit(a.repo,json.loads(a.candidates.read_text())),sort_keys=True,indent=1)+'\n')
