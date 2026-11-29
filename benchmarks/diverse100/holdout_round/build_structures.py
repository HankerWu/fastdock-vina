"""Build cognate, validated cross and fixed-water input arms without engine output."""
import argparse
import csv
import gzip
import hashlib
import itertools
import json
from pathlib import Path
import shutil
import sys
import tarfile

import numpy as np
from scipy.spatial import cKDTree

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from release import transform


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path)
    p.add_argument("cache",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("release",type=Path)
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    a.release.mkdir(parents=True,exist_ok=True)
    tasks=[]; metadata={}; excluded=[]
    for gene,pdbs in (("SLC5A2",("8HB0","8HEZ")),("FOLR1",("4LRH",)),("FOLH1",("3BI1","3D7H"))):
        for pdb in pdbs:
            src=a.source/"complexes"/gene/pdb
            m=json.loads((src/"metadata.json").read_text())
            metadata[pdb]=m
            for name in ("ligand.pdbqt","receptor.pdbqt","reference.json","metadata.json"):
                shutil.copyfile(src/name,a.out/(pdb+"-"+name))
            if gene!="SLC5A2":continue
            raw=gzip.decompress((a.cache/(pdb+".pdb.gz")).read_bytes()).decode().splitlines()
            xyz=lambda l:[float(l[k:k+8]) for k in (30,38,46)]
            ligand=[xyz(l) for l in raw if l.startswith("HETATM") and l[17:27]==m["deposition_ligand_id"] and l[76:78].strip() not in ("H","D")]
            tree=cKDTree(ligand)
            wet=[l for l in raw if l.startswith("HETATM") and l[17:20]=="HOH" and l[76:78].strip()=="O" and l[16]==" " and float(l[54:60])==1 and tree.query(xyz(l))[0]<=3.5]
            dry=(src/"receptor.pdbqt").read_text()
            start=max(int(l[6:11]) for l in dry.splitlines() if l.startswith(("ATOM","HETATM")))
            add="".join(l[:6]+f"{start+i:5d}"+l[11:66]+"     0.000 OA\n" for i,l in enumerate(wet,1))
            (a.out/(pdb+"-water.pdbqt")).write_text(dry+add)
            metadata[pdb]["added_water"]=[l[17:27] for l in wet]
        if gene!="SLC5A2":continue
        for sp,rp in itertools.product(pdbs,repeat=2):
            s,r=metadata[sp],metadata[rp]
            ref=sp+"-reference.json"
            if sp!=rp:
                try: rot,trans,details=transform(s,r)
                except ValueError as err:
                    excluded.append(dict(source=sp,receiver=rp,reason=str(err)));continue
                c=json.loads((a.out/ref).read_text())
                ref=f"{sp}-{rp}-reference.json"
                c["references"]=(np.asarray(c["references"])@rot+trans).tolist()
                (a.out/ref).write_text(json.dumps(c,separators=(",",":"))+"\n")
                (a.out/(sp+"-"+rp+"-alignment.json")).write_text(json.dumps(details)+"\n")
            for arm in ("dry","water"):
                tasks.append(dict(task_id=f"{gene}_{sp}_{rp}_{arm}",target=gene,uniprot=s["uniprot"],family=s["family"],
                               split="prospective_validation",task_type="cognate" if sp==rp else "cross",arm=arm,ligand_pdb=sp,receiver_pdb=rp,
                               receptor=rp+("-receptor.pdbqt" if arm=="dry" else "-water.pdbqt"),ligand=sp+"-ligand.pdbqt",reference=ref,
                               **{"center_"+k:round(v,6) for k,v in zip("xyz",r["center"])},size_x=26,size_y=26,size_z=26))
    with (a.release/"tasks.csv").open("w") as f:
        w=csv.DictWriter(f,fieldnames=list(tasks[0]),lineterminator="\n");w.writeheader();w.writerows(tasks)
    (a.release/"preparation.json").write_text(json.dumps({"excluded_cross":excluded,"structures":{p:{k:v for k,v in m.items() if k in ("target","pdb","component","metal","charge","waters_within_3p5","added_water","pdb_sha256","ccd_sha256","receptor_sha256","ligand_sha256")} for p,m in metadata.items()}},indent=2)+"\n")
    with tarfile.open(a.release/"inputs.tar.xz","w:xz") as t:
        for f in sorted(a.out.iterdir()):
            info=t.gettarinfo(f,f.name);info.mtime=info.uid=info.gid=0;info.uname=info.gname=""
            with f.open("rb") as stream:t.addfile(info,stream)

if __name__=="__main__":
    main()
