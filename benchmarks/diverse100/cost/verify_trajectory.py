"""Offline audit of native timing attempts, allocation, eligible pairs and continuous pose errors."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys
import tarfile
import tempfile

from trajectory_match import GROUPS, ROLES, VERIFY, read_csv, select, sha, summary

HERE=Path(__file__).resolve().parent


def require(value,message):
    if not value:
        raise ValueError(message)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("work",type=Path,help="Directory containing raw.tar.xz, allocations, confirmation, selection and cells")
    p.add_argument("--manifest",type=Path,required=True)
    p.add_argument("--data",type=Path,required=True)
    p.add_argument("--repo",type=Path,default=HERE.parents[2])
    args=p.parse_args()
    registry={r["engine"]:r["elf_sha256"] for r in read_csv(args.repo/"benchmarks/diverse100/engine_lock.csv")}
    sys.path.insert(0,str(args.repo/"benchmarks/diverse100"))
    from evaluate_poses import references,models
    sys.path.insert(0,str(args.repo/"benchmarks/receptor_linkage/aurora"))
    from pose_probe import mapped_rmsd
    selection=json.loads((args.work/"selected.json").read_text())
    require(selection["manifest_sha256"]==sha(args.manifest),"selection manifest changed")
    observed=select(read_csv(args.manifest))
    require([(x["task_id"],x["split"]) for x in observed]==[(x["task_id"],x["split"]) for x in selection["tasks"]],"selection differs")
    allocations=json.loads((args.work/"allocations.json").read_text())
    confirms=json.loads((args.work/"confirmation.json").read_text())
    cells={(r["task_id"],r["role"],r["seed"]):r for r in read_csv(args.work/"cells.csv")}
    with tempfile.TemporaryDirectory() as tmp:
        base=Path(tmp)
        with tarfile.open(args.work/"raw.tar.xz") as tar:
            tar.extractall(base,filter="data")
        runs={}
        for f in (base/"raw").rglob("*.json"):
            r=json.loads(f.read_text())
            require(r["elf_sha256"]==registry[r["role"]] and r["manifest_sha256"]==selection["manifest_sha256"],f)
            require(r["log_sha256"]==sha(f.with_suffix(".log")),f)
            pool=base/r["pose"]
            require((r["pose_sha256"] is None and not pool.exists()) or (pool.is_file() and sha(pool)==r["pose_sha256"]),f)
            runs[r["task_id"],r["stage"],r["role"],r["seed"],r["traj"],r["rep"]]=r
        seen=set()
        def triple(q,stage,role,seed,n):
            keys=[(q,stage,role,seed,n,i) for i in range(3)]
            seen.update(keys)
            return summary([runs[k] for k in keys])
        for task in observed:
            q=task["task_id"]; arms=allocations[q]["arms"]
            ref=triple(q,"fit","official",771503,4)
            for role in ROLES:
                seen.add((q,"warm",role,771499,1,0))
                last,alloc,n=None,None,4
                for point in arms[role]["points"]:
                    s=triple(q,"fit",role,771503,n)
                    require({"exhaustiveness":n,**s}==point,"calibration point mismatch")
                    if not s["identical"]:break
                    if s["median"]==ref["median"]:
                        alloc=n
                        break
                    if last and (s["median"]-ref["median"])*(last["median"]-ref["median"])<=0:
                        alloc=round(last["exhaustiveness"]+(n-last["exhaustiveness"])*(ref["median"]-last["median"])/(s["median"]-last["median"]))
                        break
                    last=point
                    n=n*2 if s["median"]<ref["median"] else n//2
                require(alloc==arms[role]["exhaustiveness"],"allocation mismatch")
            serials,xyz=references(args.data/task["reference"])
            for seed in VERIFY:
                anchor=triple(q,"verify","official",seed,4) if arms["official"]["exhaustiveness"] is not None else None
                gates={}
                for role in ROLES:
                    n=arms[role]["exhaustiveness"]
                    result=confirms[q][str(seed)][role]
                    cell=cells[(q,role,str(seed))]
                    if n is None or anchor is None:
                        require(result["matched"] is False and cell["paired_matched"]=="0","unallocated role")
                        gates[role]=False
                        continue
                    line=triple(q,"verify",role,seed,n)
                    ratio=line["median"]/anchor["median"]
                    accepted=all(x["identical"] and x["spread"]<=1.25 for x in (line,anchor)) and 0.8<=ratio<=1.25
                    gates[role]=accepted
                    require(ratio==result["ratio_to_official"] and line["cpu_s"]==result["cpu_s"]
                            and result["matched"]==accepted and int(cell["paired_matched"])==accepted,"verification mismatch")
                    pool=base/result["pose"]
                    values=[float(mapped_rmsd(coords,xyz)) for _,_,coords in models(pool,serials)] if pool.exists() else []
                    require(len(values)==int(cell["modes"]),"mode count differs")
                    if values:
                        require(abs(values[0]-float(cell["top1_A"]))<1e-6 and abs(min(values)-float(cell["oracle_A"]))<1e-6,"RMSD differs")
                require(all(int(cells[(q,r,str(seed))]["three_baselines_matched"])==all(gates[z] for z in ROLES[:3]) for r in ROLES),"joint gate differs")
        require(seen==set(runs),"unaccounted native receipts")
    print(f"Verified {len(runs)} native attempts and {len(cells)} arm/case/seed decisions.")


if __name__=="__main__":
    main()
