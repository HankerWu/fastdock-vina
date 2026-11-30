"""Acquire and freeze the two human MGAM deposits, cross-references, and exposure classifications."""
import argparse
from collections import Counter
import csv
import gzip
import itertools
import json
from pathlib import Path
import sys

import gemmi
import numpy as np
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold

HERE=Path(__file__).resolve().parent
D100=HERE.parents[1]/"diverse100"
sys.path.insert(0,str(D100))
from acquire import get
from prepare import one
from release import dump, gemmi_residues, pocket, sha, similarity, transform

CASES={"3L4U":"DSK","3L4W":"MIG"}


def freeze(work):
    cache=work/"cache"
    data=work/"inputs"
    cache.mkdir(parents=True,exist_ok=True)
    data.mkdir(exist_ok=True)
    profile=json.loads(get(cache,"O43451.json","https://rest.uniprot.org/uniprotkb/O43451.json").read_text())
    if profile["primaryAccession"]!="O43451" or profile["organism"]["taxonId"]!=9606:
        raise ValueError("Wrong UniProt entity")
    pfam={i["id"] for i in profile["uniProtKBCrossReferences"] if i["database"]=="Pfam"}
    old=json.loads(gzip.decompress((D100/"holdout_round/isolation_profiles.json.gz").read_bytes()))
    scaffolds={}
    for path in (D100/"affinity/labels.csv",D100/"holdout_round/assay/labels.csv",
                 D100.parent/"geometry_comparison/affinity/panel.csv"):
        for row in csv.DictReader(path.open()):
            scaffolds.setdefault(row["target"],set()).add(MurckoScaffold.MurckoScaffoldSmiles(mol=Chem.MolFromSmiles(row["smiles"])))
    new={}
    excluded=[]
    for pdb,compound in CASES.items():
        row=dict(pdb=pdb,chain="A",target="MGAM",family="other_enzyme",uniprot="O43451",frozen_component=compound)
        try:
            new[pdb]=one(row,cache,data,set())
        except (ValueError,RuntimeError) as err:
            excluded.append(dict(stage="preparation",pdb=pdb,error=str(err)))
    seq=profile["sequence"]["value"]
    isolation=[]
    for pdb,m in new.items():
        f,_=pocket(m,data/f"complexes/MGAM/{pdb}/receptor.pdbqt")
        for target,r in old.items():
            other=r.get("seq")
            match=gemmi.align_string_sequences(gemmi_residues(seq),gemmi_residues(other),[],gemmi.AlignmentScoring("b")).match_count / max(len(seq),len(other)) if other else None
            scores=[similarity(f,Counter({tuple(v[:3]):v[3] for v in o["fp"]})) for o in r["structures"]]
            common=sorted(pfam.intersection(r.get("pfam",[])))
            shared=m["scaffold"] in ({o["scaffold"] for o in r["structures"]}|scaffolds.get(target,set()))
            isolation.append(dict(pdb=pdb,old_target=target,sequence_match=match,pocket_max=max(scores,default=None),
                shared_pfam=common,shared_scaffold=shared,linked=bool(common or shared or (match or 0)>=.4 or max(scores,default=0)>=.65)))
    tasks=[]
    for sp,rp in itertools.product(CASES,repeat=2):
        key=f"MGAM_{sp}_{rp}"
        if sp not in new or rp not in new:
            excluded.append(dict(stage="task",task_id=key,error="unavailable required preparation"));continue
        folder=f"complexes/MGAM/{sp}"
        ref=folder+"/reference.json"
        if sp!=rp:
            try:
                rot,trans,align=transform(new[sp],new[rp])
            except ValueError as err:
                excluded.append(dict(stage="alignment",task_id=key,error=str(err)));continue
            reference=json.loads((data/ref).read_text())
            reference["references"]=(np.array(reference["references"])@rot+trans).tolist()
            dump(data/(key+".alignment.json"),align)
            ref=key+".reference.json"
            dump(data/ref,reference)
        row=dict(task_id=key,target="MGAM",family="other_enzyme",split="supplemental_transfer",
                 task_type="cognate" if sp==rp else "cross",receptor=f"complexes/MGAM/{rp}/receptor.pdbqt",
                 ligand=folder+"/ligand.pdbqt",reference=ref)
        for axis,c in zip("xyz",new[rp]["center"]):
            row["center_"+axis]=round(c,6);row["size_"+axis]=26
        tasks.append(row)
    dump(work/"freeze.json",dict(scheduled=list(CASES),passed=list(new),failures=excluded,tasks=tasks,
         sequence_pfam=sorted(pfam),exposure=isolation,
         sha256={str(p.relative_to(work)):sha(p) for base in (cache,data) for p in sorted(base.rglob("*")) if p.is_file()}))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("work",type=Path);a=p.parse_args()
    freeze(a.work)
