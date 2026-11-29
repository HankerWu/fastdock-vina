"""Screen deposited substrate-free 9KKW against each frozen SGLT2 holo reference."""
import argparse
import json
import re
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
import apo


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("cache","data","out"):p.add_argument(key,type=Path)
    args=p.parse_args()
    candidates=json.loads((HERE/"candidates.json").read_text())
    rows=[]
    # The 9KKW deposit directly identifies the substrate-free state. Wibowo et al.
    # (PNAS 2013, Table S1) identify these three specific acidic FOLR1 forms as apo.
    screens={"9KKW":(["8HB0","8HEZ"],r"\bSUBSTRATE-FREE\b"),
             **{pdb:(["4LRH"],r"\bFOLR1\b.*ACIDIC PH") for pdb in ["4KM6","4KM7","4KMX"]}}
    for code,(queries,title_check) in screens.items():
        receiver,=(r for r in candidates if r["pdb"]==code)
        apo.APO_TITLE=re.compile(title_check)
        for pdb in queries:
            folder=args.data/"complexes"/receiver["target"]/pdb
            meta=json.loads((folder/"metadata.json").read_text())
            row={"source":pdb,"receiver":code,"receiver_sha256":apo.sha(args.cache/(code+".pdb.gz"))}
            try:
                row["prepared"]=apo.prepare_candidate(receiver,meta,folder,args.out,args.cache)
            except ValueError as err:
                row["failure"]=str(err)
            rows.append(row)
    args.out.mkdir(exist_ok=True,parents=True)
    (args.out/"apo_screen.json").write_text(json.dumps(rows,indent=2)+"\n")

if __name__=="__main__":main()
