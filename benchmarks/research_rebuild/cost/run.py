"""Serial process CPU calibration and immutable held-out confirmation on 4LRH."""

import argparse
import hashlib
import json
import math
import os
import re
import statistics
import subprocess
import tarfile
import tempfile
import time
from pathlib import Path

import numpy as np


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(path, data):
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2)+"\n")


def pose_errors(path, reference):
    refs = np.array(reference["references"])
    errors = []
    for block in path.read_text().split("ENDMDL"):
        atoms = {int(line[6:11]): [float(line[a:a+8]) for a in (30,38,46)] for line in block.splitlines()
                 if line.startswith(("ATOM  ","HETATM"))}
        if atoms:
            pos = np.array([atoms[i] for i in reference["serials"]])
            errors.append(float(np.sqrt(np.square(pos-refs).sum(axis=2).mean(axis=1)).min()))
    return errors


def run(inputs, prod, halton, out):
    assert not out.exists(), "use a fresh output directory"
    out.mkdir(parents=True)
    cpus = sorted(os.sched_getaffinity(0))
    cpu = cpus[-1]
    os.sched_setaffinity(0,{cpu})
    engines = dict(production=prod.resolve(),halton=halton.resolve())
    inputs = inputs.resolve()
    reference = json.loads((inputs/"4LRH-reference.json").read_text())
    names = ["4LRH-"+s for s in ["ligand.pdbqt","receptor.pdbqt","reference.json"]]
    provenance = dict(allowed_cpus=cpus, pinned_cpu=cpu,exclusive_host=False,
            binaries={k:digest(v) for k,v in engines.items()}, inputs={p:digest(inputs/p) for p in names},
            candidate_commit="b3c5e4696f62319a0bf4e59b252b61298bfda8c3", runs=[])
    assert provenance["binaries"] == dict(production="7e4628dbde385430af9ba56dd80c9c3384fa75744018517c350cc10f0f985615",
            halton="e91675e145b7a9e1488fa062033d29a60bc17c7b7f5eae9742b19d658d036d1c")
    args = ["--receptor",names[1],"--ligand",names[0],"--center_x","6.427656","--center_y","21.756937",
            "--center_z","2.222313","--size_x","26","--size_y","26","--size_z","26","--cpu","1",
            "--exhaustiveness","3","--num_modes","9","--energy_range","100","--search_counters"]
    with tempfile.TemporaryDirectory() as folder:
        temp = Path(folder)
        def measure(phase,arm,seed,cap,repeat):
            idx = len(provenance["runs"])
            label = f"{idx:02d}-{phase}-{arm}-{seed}-{cap}-{repeat}"
            pool = temp/(label+".pdbqt")
            log = temp/(label+".log")
            argv = args+["--seed",str(seed),"--max_evals",str(cap)]
            if arm=="halton":
                argv+=["--absolute_starts","halton"]
            with log.open("wb") as f:
                start = time.perf_counter()
                proc = subprocess.Popen([engines[arm],*argv,"--out",pool],cwd=inputs,stdout=f,stderr=subprocess.STDOUT)
                _,status,usage = os.wait4(proc.pid,0)
                wall = time.perf_counter()-start
                proc.returncode = os.waitstatus_to_exitcode(status)
            row = dict(phase=phase,arm=arm,seed=seed,cap=cap,repeat=repeat,argv=argv+["--out",pool.name],
                       exit_code=proc.returncode,cpu_s=usage.ru_utime+usage.ru_stime,user_s=usage.ru_utime,
                       system_s=usage.ru_stime,wall_s=wall,rss_kib=usage.ru_maxrss,log=log.name,
                       log_sha256=digest(log),pose_sha256=digest(pool) if pool.exists() else None)
            content = log.read_text()
            row["counters"] = {k:sum(map(int,re.findall(r"\b"+k+r"=(\d+)",content))) for k in
                               ("hunt_calls","hunt_evals","second_calls","second_evals","explicit_calls","explicit_evals")}
            row["rmsd_A"] = pose_errors(pool,reference) if pool.exists() else []
            provenance["runs"].append(row)
            save(out/"runs.json",provenance)
            print(label,round(row["cpu_s"],4),flush=True)
            return row
        def subset(phase, arm, **keys):
            return [r for r in provenance["runs"] if r["phase"]==phase and r["arm"]==arm
                    and all(r[k]==v for k,v in keys.items())]
        def valid(rows):
            return all(r["exit_code"]==0 and r["rmsd_A"] for r in rows) and len({r["pose_sha256"] for r in rows})==1
        arms = ["production","halton"]
        caps = (6000,48000)
        for repeat in range(2):
            for k,cap in enumerate(caps if repeat==0 else caps[::-1]):
                for arm in (arms if (repeat+k)%2==0 else arms[::-1]):
                    measure("train",arm,671003,cap,repeat)
        training = {arm:[subset("train",arm,cap=cap) for cap in caps] for arm in arms}
        centers = {a:[statistics.median(r["cpu_s"] for r in group) for group in gs] for a,gs in training.items()}
        lo = max(v[0] for v in centers.values())
        hi = min(v[1] for v in centers.values())
        calib = dict(training_median_cpu_s=centers, lower_s=lo, upper_s=hi,
                     eligible=lo<hi and all(valid(g) for gs in training.values() for g in gs))
        if calib["eligible"]:
            target = math.sqrt(lo*hi)
            budgets = {a:round(caps[0]+(caps[1]-caps[0])*(target-v[0])/(v[1]-v[0])) for a,v in centers.items()}
            calib.update(target_cpu_s=target, frozen_caps=budgets)
        save(out/"calibration.json",calib)
        reports = []
        if calib["eligible"]:
            seeds=(671029,671051)
            for repeat in range(3):
                for j,seed in enumerate(seeds if repeat%2==0 else seeds[::-1]):
                    for arm in (arms if (repeat+j)%2==0 else arms[::-1]):
                        measure("confirm",arm,seed,budgets[arm],repeat)
            for seed in seeds:
                groups = {arm:subset("confirm",arm,seed=seed) for arm in arms}
                times = {a:np.array([r["cpu_s"] for r in g]) for a,g in groups.items()}
                ratio = times["halton"]/times["production"]
                spread = {a:float(v.max()/v.min()) for a,v in times.items()}
                target_ratio={a:(v/target).tolist() for a,v in times.items()}
                gates = dict(complete_and_identical=all(len(g)==3 and valid(g) for g in groups.values()),
                             repeat_max_min=all(v<=1.25 for v in spread.values()),
                             paired_ratio=bool(np.all((ratio>=.8)&(ratio<=1.25))),
                             target_ratio=all(.8<=x<=1.25 for v in target_ratio.values() for x in v))
                metrics = {}
                for a, g in groups.items():
                    e = np.array(g[0]["rmsd_A"])
                    metrics[a] = (dict(top1_A=e[0],best3_A=min(e[:3]),best5_A=min(e[:5]),oracle_A=min(e),
                                regret_A=e[0]-min(e),severe=bool(e[0]>5),n_modes=len(e))
                                if len(e) else dict(n_modes=0))
                delta=(metrics["halton"]["top1_A"]-metrics["production"]["top1_A"]
                       if all(m["n_modes"] for m in metrics.values()) else None)
                reports.append(dict(seed=seed,qualified=all(gates.values()),gates=gates,max_min=spread,
                                    halton_over_prod=ratio.tolist(),cost_over_target=target_ratio,structure=metrics,
                                    delta_top1_A=delta))
        qualified = [r["delta_top1_A"] for r in reports if r["qualified"]]
        save(out/"confirmation.json",dict(planned_seed_pairs=2,executed=len(reports),qualified=len(qualified),
                  calibrated_mean_delta_top1_A=statistics.mean(qualified) if qualified else None,seeds=reports))
        with tarfile.open(out/"raw.tar.xz","w:xz") as archive:
            for p in sorted(temp.iterdir()):
                archive.add(p,arcname=p.name)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("inputs","prod","halton","out"):
        p.add_argument(k,type=Path)
    run(**vars(p.parse_args()))
