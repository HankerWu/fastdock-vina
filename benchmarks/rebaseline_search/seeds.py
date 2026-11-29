"""Execute all four real sources on the eight locked new random streams."""
import argparse
import hashlib
import json
import statistics
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

from fixed import HERE, panel
from completion import archive
from evaluate import read, summaries, verify

SEEDS = [int.from_bytes(hashlib.sha256(f"FastDock-BFGS-replication-v1/{i}".encode()).digest()[:4],"big")
         % 2147483646 + 1 for i in range(8)]


def job(spec):
    arm, binary, raw, cell = spec
    execute = panel.execute
    def record(cmd, log, timeout):
        log.with_suffix(".argv.json").write_text(json.dumps(cmd,indent=2)+"\n")
        return execute(cmd,log,timeout)
    panel.execute=record
    try:
        return panel.dock(spec)
    finally:
        panel.execute=execute


def run(binaries, candidate, work, out, jobs):
    fixtures=work / "fixtures"
    specs=[s for s in panel.panel(fixtures) if s[0]=="reciprocal" and s[-2]==85231]
    assert len(specs)==10 and len(set(SEEDS))==8
    tasks=[]
    observed={}
    for role in panel.ARMS:
        binary=candidate if role=="candidate" else binaries/role/"vina"
        sha=panel.digest(binary)
        if role=="candidate":
            expected=(HERE/"preimage/binary.sha256").read_text().strip()
        else:
            versions=json.loads((HERE.parent/"fork_structure/builds.json").read_text())["versions"]
            expected=versions["candidate" if role=="stable" else role]["binary_sha256"]
        assert sha==expected,(role,sha,expected)
        out_role=work/role
        (out_role/"raw").mkdir(parents=True)
        (out_role/"binary.sha256").write_text(sha+"\n")
        for cell in specs:
            for seed in SEEDS:
                item=(role,binary,out_role/"raw",(*cell[:-2],seed,cell[-1]))
                ident=f"{role}-{cell[2]['pdb']}-{cell[3]['pdb']}-{seed}"
                tasks.append((hashlib.sha256(ident.encode()).digest(),item))
        observed[role]=[]
    with ProcessPoolExecutor(jobs) as pool:
        for row, ranks in pool.map(job,[x for _,x in sorted(tasks)]):
            observed[row["arm"]].append((row,ranks))
    for role, result in observed.items():
        part=work/role
        panel.csvfile(part/"cells.csv",[r for r,_ in result])
        panel.csvfile(part/"ranks.csv",[m for _,ranks in result for m in ranks])
        archive(part,out/role,80)


def analyze(data, out):
    out.mkdir(parents=True,exist_ok=True)
    cells=[]
    for role in panel.ARMS:
        part=data/role
        assert verify(part,80)==json.loads((part/"verification.json").read_text())
        rows=read(part/"cells.csv")
        assert len(rows)==80 and {int(r["seed"]) for r in rows}==set(SEEDS)
        cells.extend(rows)
    panel.csvfile(out/"cells.csv",cells)
    summaries(out)
    pairs=read(out/"paired.csv")
    perseed,uncertainty=[],[]
    for role in panel.ARMS[:-1]:
        rows=[r for r in pairs if r["baseline"]==role]
        for seed in SEEDS:
            sub=[r for r in rows if int(r["seed"])==seed]
            valid=[r for r in sub if r["delta_first"]]
            assert len(sub)==10
            perseed.append(dict(baseline=role,seed=seed,scheduled=len(sub),valid=len(valid),
                **{f:statistics.mean(float(r[f]) for r in valid)
                   for f in ("delta_first","delta_best","delta_regret")}))
        deltas=[r["delta_first"] for r in perseed if r["baseline"]==role]
        bytarget=defaultdict(list)
        for r in rows:
            if r["delta_first"]:
                bytarget[r["target"]].append(float(r["delta_first"]))
        means={k:statistics.mean(v) for k,v in bytarget.items()}
        loo=[statistics.mean(x for k,x in means.items() if k!=omit) for omit in means]
        uncertainty.append(dict(baseline=role,n_seeds=8,n_targets=len(means),
                   seed_mean=statistics.mean(deltas),seed_min=min(deltas),seed_median=statistics.median(deltas),
                   seed_max=max(deltas),seed_population_sd=statistics.pstdev(deltas),
                   improved_seeds=sum(x<0 for x in deltas),worse_seeds=sum(x>0 for x in deltas),
                   min_leave_one_target_out=min(loo),max_leave_one_target_out=max(loo)))
    panel.csvfile(out/"by_seed.csv",perseed)
    panel.csvfile(out/"sensitivity.csv",uncertainty)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    sp=p.add_subparsers(dest="op",required=True)
    s=sp.add_parser("run")
    for arg in ("binaries","candidate","work","out"):
        s.add_argument(arg,type=lambda s: Path(s).resolve())
    s.add_argument("--jobs",type=int,default=4)
    a=sp.add_parser("analyze")
    a.add_argument("--write",action="store_true")
    kw=vars(p.parse_args())
    if kw.pop("op")=="run":
        run(**kw)
    elif kw["write"]:
        analyze(HERE/"seeds",HERE/"seeds/comparison")
    else:
        with TemporaryDirectory() as tmp:
            analyze(HERE/"seeds",Path(tmp))
            for path in Path(tmp).iterdir():
                assert path.read_bytes()==(HERE/"seeds/comparison"/path.name).read_bytes()
