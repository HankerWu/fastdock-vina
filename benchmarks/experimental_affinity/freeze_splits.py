"""Build group assignments from identities, provenance and predeclared eligibility only."""
import argparse
import csv
import hashlib
import itertools
import math
from collections import defaultdict
from pathlib import Path

from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator

from build_measurements import HERE, rows, table

SALT="fastdock-experimental-affinity-v1"
COHORT={"BACE1":"iminohydantoin","T4L_L99A":"straight_alkylbenzenes","FOLR1":"folate_analogues","FOLR2":"folate_analogues"}
ELIGIBLE={"core_direct","secondary_enzyme_Ki","development_triangulated"}


def order(key):
    return hashlib.sha256((SALT+"|"+key).encode()).hexdigest()


def freeze(source, output):
    measurements=rows(source/"measurements.csv")
    chem={r["ligand_id"]:r for r in rows(source/"ligands.csv")}
    groups=defaultdict(set)
    eligible=[r for r in measurements if r["tier"] in ELIGIBLE]
    for r in eligible:
        groups[COHORT[r["target"]]].add(r["ligand_id"])
    chosen=set()
    for members in groups.values():
        ordered=sorted(members,key=lambda ligand:order(chem[ligand]["inchikey"]))
        chosen.update(ordered[:math.ceil(len(ordered)*.25)])
    ligand_ids=sorted(set.union(*groups.values()))
    fingerprint=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048,includeChirality=True)
    fps={k:fingerprint.GetFingerprint(Chem.MolFromSmiles(chem[k]["canonical_isomeric_smiles"])) for k in ligand_ids}
    graph={k:{k} for k in ligand_ids}
    similarity=[]
    for a,b in itertools.combinations(ligand_ids,2):
        tanimoto=DataStructs.TanimotoSimilarity(fps[a],fps[b])
        same=chem[a]["murcko"]==chem[b]["murcko"]
        if same or tanimoto>=0.60:
            graph[a].add(b)
            graph[b].add(a)
        similarity.append(dict(A=a,B=b,morgan_tanimoto=f"{tanimoto:.7f}",same_murcko=int(same),linked=int(same or tanimoto>=.60)))
    components={}
    for ligand in ligand_ids:
        seen,remaining=set(),[ligand]
        while remaining:
            other=remaining.pop()
            if other in seen:
                continue
            seen.add(other)
            remaining.extend(graph[other]-seen)
        components[ligand]=min(seen)
    member_rows=[]
    def add(protocol,fold,r,role,reason):
        member_rows.append(dict(protocol=protocol,fold=fold,measurement_id=r["measurement_id"],ligand_id=r["ligand_id"],
                    assay_id=r["assay_id"],tier=r["tier"],exposure=r["exposure"],role=role,reason=reason))
    all_targets=sorted({r["target"] for r in eligible})
    for r in measurements:
        ligand,target=r["ligand_id"],r["target"]
        allowed=r["tier"] in ELIGIBLE
        cohort=COHORT[target]
        add("A","grouped_random",r,("test" if ligand in chosen else "train") if allowed else "excluded",
            "public within-assay diagnostic" if allowed else r["tier"])
        # Every strict component is left out once within its target. A sole component cannot yield a fit.
        target_records=[x for x in eligible if x["target"]==target]
        target_components=sorted({components[x["ligand_id"]] for x in target_records})
        for held in target_components:
            if not allowed:
                role,reason="excluded",r["tier"]
            elif len(target_components)==1:
                role,reason="unavailable","single strict chemical component"
            else:
                role,reason=("test" if components[ligand]==held else "train"),"public diagnostic"
            add("B",target+"/"+held,r,role,reason)
        add("C",target,r,"unavailable" if allowed else "excluded",
            "single predeclared literature series within target: "+cohort if allowed else r["tier"])
        for held in all_targets:
            held_ligands={x["ligand_id"] for x in eligible if x["target"]==held}
            if not allowed:
                role,reason="excluded",r["tier"]
            elif target==held:
                role,reason="test","public target holdout; retain eligibility tier"
            elif ligand in held_ligands:
                role,reason="purged","same molecule as held-out target"
            else:
                role,reason="train","cross-stratum training requires a separate prespecified endpoint model"
            add("D",held,r,role,reason)
        add("E","unseen_family",r,"excluded",r["exposure"])
    output.mkdir(parents=True,exist_ok=True)
    table(output/"split_membership.csv",member_rows)
    table(output/"chemical_neighbors.csv",similarity)
    status=defaultdict(list)
    for r in member_rows:
        status[(r["protocol"],r["fold"],r["assay_id"])].append(r)
    counts=[]
    for (protocol,fold,assay),rs in sorted(status.items()):
        nums={role:sum(r["role"]==role for r in rs) for role in ("train","test","purged","excluded","unavailable")}
        counts.append(dict(protocol=protocol,fold=fold,assay_id=assay,**nums,test_pairs_possible=math.comb(nums["test"],2)))
    table(output/"split_counts.csv",counts)

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source",type=Path,default=HERE)
    parser.add_argument("--out",type=Path,default=HERE)
    args=parser.parse_args()
    freeze(args.source,args.out)
