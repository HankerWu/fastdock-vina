"""Check exact scaffold exposure and finite-prefix geometry without using docking labels."""
import csv
import gzip
import json
from pathlib import Path
import re
import sys

import pandas as pd
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold
from run import BENCH, D100, HERE, panel_run


def scaffold(smiles):
    return MurckoScaffold.MurckoScaffoldSmiles(mol=Chem.MolFromSmiles(smiles))


def diagnostics(work, out):
    profiles=json.loads(gzip.decompress((D100/"holdout_round/isolation_profiles.json.gz").read_bytes()))
    seen={s["scaffold"] for target,entry in profiles.items() if target!="FOLR1" for s in entry["structures"]}
    series=set()
    for path in (D100/"affinity/labels.csv", BENCH/"geometry_comparison/affinity/panel.csv",D100/"holdout_round/assay/labels.csv"):
        series.update(scaffold(r["smiles"]) for r in panel_run.rows(path) if r["target"]!="FOLR1")
    rows=[]
    for item in json.loads((work/"folate_preparation.json").read_text())["molecules"]:
        s=scaffold(item["model_smiles"])
        rows.append(dict(compound=item["compound"],scaffold=s,match_structural_scaffold=int(s in seen),
                         match_affinity_scaffold=int(s in series)))
    pd.DataFrame(rows).to_csv(out/"folate_scaffolds.csv",index=False)
    primes=[]
    for i in range(2,4096):
        if all(i%p for p in primes if p*p<=i):
            primes.append(i)
    rows=[]
    for receipt in sorted((work/"raw").glob("nominal.*.halton.410017.json")):
        r=json.loads(receipt.read_text());t=r["task"]
        if t["target"]=="FOLR1":continue
        ligand=(work/"inputs"/t["ligand"]).read_text()
        dim=len(re.findall(r"^BRANCH\s",ligand,flags=re.M))
        log=receipt.with_suffix(".log").read_text()
        for index,n in re.findall(r"Search trajectory: index=(\d+) steps=(\d+)",log):
            slow=sum(p>int(n) for p in primes[6:6+dim])
            rows.append(dict(task_id=t["task_id"],trajectory=int(index),torsions=dim,
                             absolute_starts=int(n),torsion_bases_larger_than_prefix=slow))
    pd.DataFrame(rows).to_csv(out/"halton_prefixes.csv",index=False)


if __name__=="__main__":
    diagnostics(Path(sys.argv[1]),Path(sys.argv[2]))
