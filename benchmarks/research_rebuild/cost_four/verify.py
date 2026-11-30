"""Independent reconstruction from the published times and every serialized PDBQT."""

import argparse
import hashlib
import itertools
import json
import math
import re
import statistics
import tarfile
from pathlib import Path


def verify(results,reference_path):
    def load(name):
        return json.loads((results/name).read_text())
    state=load("runs.json")
    reference=json.loads(reference_path.read_text())
    assert hashlib.sha256(reference_path.read_bytes()).hexdigest()==state["inputs"][reference_path.name]
    runs=state["runs"]
    with tarfile.open(results/"raw.tar.xz") as raw:
        modes=0
        for row in runs:
            log=raw.extractfile(row["log"]).read()
            assert hashlib.sha256(log).hexdigest()==row["log_sha256"]
            for key,value in row["counters"].items():
                parts=re.findall(r"\b"+key+r"=(\d+)",log.decode())
                assert (sum(map(int,parts)) if parts else None)==value
            assert math.isclose(row["cpu_s"],row["user_s"]+row["system_s"],rel_tol=0,abs_tol=1e-15)
            if row["pose_sha256"] is None:
                assert not row["rmsd_A"]
                continue
            pdbqt=raw.extractfile(row["log"][:-4]+".pdbqt").read()
            assert hashlib.sha256(pdbqt).hexdigest()==row["pose_sha256"]
            calc=[]
            atoms={}
            for line in pdbqt.decode().splitlines():
                if line.startswith(("ATOM  ","HETATM")):
                    atoms[int(line[6:11])]=[float(line[pos:pos+8]) for pos in (30,38,46)]
                elif line.startswith("ENDMDL"):
                    xyz=[atoms[i] for i in reference["serials"]]
                    calc.append(min(math.sqrt(sum(math.dist(x,y)**2 for x,y in zip(xyz,ref,strict=True))/len(xyz))
                                    for ref in reference["references"]))
                    atoms={}
            assert len(calc)==len(row["rmsd_A"])
            assert all(abs(x-y)<1e-10 for x,y in zip(calc,row["rmsd_A"]))
            modes+=len(calc)
    def rows(phase, **keys):
        return [r for r in runs if r["phase"]==phase and all(r[k]==v for k,v in keys.items())]
    arms=("official","parent","production","halton")
    caps=dict(official=[2000,40000,180000],parent=[4000,80000,360000],production=[8000,160000,650000],
              halton=[8000,160000,650000])
    mids={a:[statistics.median(r["cpu_s"] for r in rows("train",arm=a,cap=cap)) for cap in caps[a]] for a in arms}
    train=load("training.json")
    assert mids==train["training_medians_s"]
    train_pass=True
    for a in arms:
        x=mids[a]
        train_pass &= x[0]<x[1]<x[2]
        for cap in caps[a]:
            records=rows("train",arm=a,cap=cap)
            train_pass &= len(records)==2 and len({r["pose_sha256"] for r in records})==1
            train_pass &= all(r["rmsd_A"] and r["exit_code"]==0 for r in records)
    train_pass &= max(x[0] for x in mids.values())<min(x[-1] for x in mids.values())
    assert bool(train_pass)==train["eligible"]
    confirm=load("confirmation.json")
    checked=[]
    if train["eligible"]:
        t=math.sqrt(max(x[0] for x in mids.values())*min(x[-1] for x in mids.values()))
        assert abs(train["target_cpu_s"]-t)<1e-12
        pilot=load("pilot.json")
        for a,v in mids.items():
            j=int(t>v[1])
            derivative=(v[j+1]-v[j])/(caps[a][j+1]-caps[a][j])
            c=round(caps[a][j]+(t-v[j])/derivative)
            assert train["pilot_caps"][a]==c
            run,=rows("pilot",arm=a)
            assert run["cap"]==c
            if abs(run["cpu_s"]/t-1)>.05:
                c=max(min(round(c+(t-run["cpu_s"])/derivative),caps[a][-1]),caps[a][0])
            assert pilot["confirmation_caps"][a]==c
        for item in confirm["seeds"]:
            costs=[]
            flags=[]
            for a in arms:
                b=rows("confirm",seed=item["seed"],arm=a)
                assert len(b)==3 and [r["repeat"] for r in b]==[0,1,2]
                assert all(r["cap"]==pilot["confirmation_caps"][a] for r in b)
                x=[r["cpu_s"] for r in b]
                flags.extend([len({r["pose_sha256"] for r in b})==1,all(r["exit_code"]==0 and bool(r["rmsd_A"]) for r in b),
                       max(x)/min(x)<=1.25,all(.8<=s/t<=1.25 for s in x)])
                e=b[0]["rmsd_A"]
                if e:
                    assert math.isclose(item["structure"][a]["top1_A"],e[0])
                    assert math.isclose(item["structure"][a]["oracle_A"],min(e))
                costs.append(x)
            for rep in zip(*costs,strict=True):
                flags.extend(.8<=u/v<=1.25 for v,u in itertools.combinations(rep,2))
            assert all(flags)==item["qualified"]
            checked.append(all(flags))
    assert sum(checked)==confirm["qualified"] and confirm["planned_seed_pairs"]==2
    return dict(processes=len(runs),poses_verified=modes,qualified=sum(checked),executed=len(checked),planned=2)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results",type=Path)
    parser.add_argument("reference",type=Path)
    args=parser.parse_args()
    print(json.dumps(verify(args.results,args.reference),indent=2))
