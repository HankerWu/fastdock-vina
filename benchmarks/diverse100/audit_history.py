"""Scan the pre-round tracked evidence tree, including table names and PDB references."""
import argparse
from collections import defaultdict
import json
import re
import subprocess
from pathlib import Path
from roster import DEFAULT_ROSTER, add_roster_argument, read_roster
BASE='2df3bd8bd78c81937a7a45ef9fbb1cfeeb7d47d6'

def audit(repo, candidates, roster_path=DEFAULT_ROSTER, base=BASE):
    roster=read_roster(roster_path)
    requested={r['target'] for r in roster}
    base=subprocess.check_output(['git','-C',str(repo),'rev-parse','--verify','--end-of-options',base+'^{commit}'],text=True).strip()
    tokens=defaultdict(set)
    for row in roster:
        for field in ('target','uniprot'):
            tokens[row[field].upper()].add(row['target'])
    for r in candidates:
        if r['target'] in requested and not r['pdb'].isdigit():
            tokens[r['pdb'].upper()].add(r['target'])
    # Matches are provisional leads for evidence review, including ambiguous symbols.
    aliases={'ANDROGEN RECEPTOR':'AR','BETA2-ADRENERGIC':'ADRB2','BETA-2 ADRENERGIC':'ADRB2','RETINOL-BINDING PROTEIN':'RBP4','THROMBIN':'F2','FACTOR XA':'F10','ACETYLCHOLINESTERASE':'ACHE','CARBONIC ANHYDRASE II':'CA2','CARBONIC ANHYDRASE 2':'CA2','ALDOSE REDUCTASE':'AKR1B1','PROLYL ISOMERASE PIN1':'PIN1','THERMOLYSIN':'THERMOLYSIN'}
    for alias,target in aliases.items():
        if target in requested:
            tokens[alias].add(target)
    pat=re.compile(r'(?<![A-Z0-9])(?:'+'|'.join(map(re.escape,sorted(tokens,key=lambda token:(-len(token),token))))+r')(?![A-Z0-9])')
    names=subprocess.check_output(['git','-C',str(repo),'ls-tree','-r','--name-only',base,'--','benchmarks','docs']).decode().splitlines()
    chosen=sorted(n for n in names if Path(n).suffix.lower() in {'.md','.tsv','.csv','.json','.py','.txt','.yml'})
    found={r['target']:set() for r in roster}
    proc=subprocess.Popen(['git','-C',str(repo),'cat-file','--batch'],stdin=subprocess.PIPE,stdout=subprocess.PIPE)
    for n in chosen:
        proc.stdin.write((base+':'+n+'\n').encode());proc.stdin.flush()
        head=proc.stdout.readline().split(); size=int(head[2]); data=proc.stdout.read(size);proc.stdout.read(1)
        if len(data)>6_000_000: continue
        # Choose the first 12 distinct (file, token) observations per target
        # in lexical order, even when several aliases occur in the same file.
        for token in sorted(set(pat.findall(n.upper()+'\n'+data.decode(errors='replace').upper()))):
            for target in tokens[token]:
                if len(found[target])<12:
                    found[target].add((token,n))
    proc.stdin.close();proc.wait()
    return {'base':base,'scope':'tracked first-party benchmark/docs text only, explicit symbol/accession/candidate PDB or aliases; historical positives conservative; negatives provisional',
            'ambiguous_tokens':{k:sorted(v) for k,v in tokens.items() if len(v)>1},
            'targets':{k:sorted(v) for k,v in found.items()}}
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('repo',type=Path);p.add_argument('candidates',type=Path);p.add_argument('out',type=Path)
    add_roster_argument(p)
    p.add_argument('--base',default=BASE,help='Pre-study history revision (resolved commit recorded in output)')
    a=p.parse_args();a.out.write_text(json.dumps(audit(a.repo,json.loads(a.candidates.read_text()),a.roster,a.base),sort_keys=True,indent=1)+'\n')
