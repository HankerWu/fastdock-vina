"""Verify raw PDB digests and compare observed chains and ligand-contact pockets."""
import argparse
import csv
import hashlib
import itertools
import json
import urllib.request
from pathlib import Path

import numpy as np
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.PDB.Polypeptide import protein_letters_3to1

from build_measurements import HERE, table

MANIFEST=HERE/"sources"/"structural_inputs.csv"


def extract(text, ligand):
    residues={}
    lig={}
    for line in text.splitlines():
        if not line.startswith(("ATOM  ","HETATM")) or line[21]!="A" or line[16] not in " A":
            continue
        if line[76:78].strip() in ("H","D"):
            continue
        atom=line[12:16].strip()
        name=line[17:20]
        key=line[22:27].strip()
        xyz=[float(line[i:i+8]) for i in (30,38,46)]
        if line.startswith("HETATM") and name==ligand:
            lig.setdefault(key,[]).append(xyz)
        elif line.startswith("ATOM") and name in protein_letters_3to1:
            entry=residues.setdefault((key,name),{})
            entry[atom]=xyz
    if len(lig)!=1:
        raise ValueError(f"Expected one ligand in chain A, found {list(lig)}")
    drug=np.array(next(iter(lig.values())))
    out=[]
    for (number,name),atoms in residues.items():
        if "CA" not in atoms:
            continue
        protein=np.array(list(atoms.values()))
        dist2=((protein[:,None,:]-drug[None,:,:])**2).sum(axis=2)
        out.append([number,protein_letters_3to1[name],atoms["CA"],bool(dist2.min()<=25)])
    return out


def snapshots(raw_dir):
    structures={}
    with MANIFEST.open() as file:
        for r in csv.DictReader(file):
            path=raw_dir/(r["pdb"]+".pdb")
            if not path.exists():
                with urllib.request.urlopen(r["url"],timeout=60) as response:
                    content=response.read()
            else:
                content=path.read_bytes()
            if hashlib.sha256(content).hexdigest()!=r["sha256"]:
                raise ValueError("Unexpected upstream PDB bytes: "+r["pdb"])
            structures[r["target"]]=dict(pdb=r["pdb"],chain="A",ligand=r["ccd"],residues=extract(content.decode(),r["ccd"]))
    return structures


def compare(structures):
    align=PairwiseAligner(mode="global",substitution_matrix=substitution_matrices.load("BLOSUM62"),
                         open_gap_score=-10,extend_gap_score=-.5)
    records=[]
    for a,b in itertools.combinations(sorted(structures),2):
        aa,bb=structures[a]["residues"],structures[b]["residues"]
        s="".join(r[1] for r in aa)
        t="".join(r[1] for r in bb)
        aln=align.align(s,t)[0]
        pairs=[(i,j) for i,j in zip(*aln.indices) if i>=0 and j>=0]
        x=np.array([aa[i][2] for i,j in pairs])
        y=np.array([bb[j][2] for i,j in pairs])
        x-=x.mean(axis=0)
        y-=y.mean(axis=0)
        u,_,vt=np.linalg.svd(x.T@y)
        fix=np.diag([1.,1.,np.linalg.det(u@vt)])
        rmsd=np.sqrt(np.mean(np.sum((x@u@fix@vt-y)**2,axis=1)))
        common=sum(aa[i][3] and bb[j][3] for i,j in pairs)
        union=sum(r[3] for r in aa)+sum(r[3] for r in bb)-common
        same=sum(s[i]==t[j] for i,j in pairs)
        records.append(dict(A=a,B=b,aligned_ca=len(pairs),identical_aa=same,observed_len_A=len(aa),observed_len_B=len(bb),
                            identity_per_aligned=f"{same/len(pairs):.5f}",global_aligned_CA_RMSD_A=f"{rmsd:.4f}",
                            pocket_A=sum(r[3] for r in aa),pocket_B=sum(r[3] for r in bb),aligned_pocket_intersection=common,
                            aligned_pocket_jaccard=f"{common/union:.5f}"))
    return records


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--from-pdb",type=Path,help="Look for ID.pdb locally, then try frozen URLs")
    p.add_argument("--snapshot-out",type=Path)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    if args.from_pdb:
        data=snapshots(args.from_pdb)
        if args.snapshot_out:
            args.snapshot_out.write_text(json.dumps(data,separators=(",",":"))+"\n")
    else:
        data=json.loads((HERE/"sources/pocket_snapshot.json").read_text())
    table(args.out,compare(data))
