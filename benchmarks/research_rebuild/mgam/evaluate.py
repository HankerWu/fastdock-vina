"""Run or replay two cognates and two cross-receptor projections with a frozen candidate."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"native"))
from run import ARMS, D100, launch, panel_run, sha
import evaluate_poses as ep


def run(work,bins,candidate,jobs):
    records=json.loads((work/"freeze.json").read_text())
    for name,identity in records["sha256"].items():
        if sha(work/name)!=identity:
            raise ValueError(name)
    registry=json.loads(bins.read_text())
    binaries={s:Path(registry[s]).resolve() for s in ("official","parent","stable")}
    binaries.update(halton=candidate.resolve(),iid=candidate.resolve())
    hashes={a:sha(p) for a,p in binaries.items()}
    locked={r["engine"]:r["elf_sha256"] for r in panel_run.rows(D100/"engine_lock.csv")}
    c=json.loads((HERE.parent/"native/build.json").read_text())["candidate_elf_sha256"]
    if any(hashes[k] != (c if k in ("iid","halton") else locked[k]) for k in ARMS):
        raise ValueError("Different executing program")
    (work/"raw").mkdir(exist_ok=True)
    cells=[]
    for task in records["tasks"]:
        box=[str(v) for k in ("center","size") for axis in "xyz"
             for v in ("--"+k+"_"+axis,task[k+"_"+axis])]
        for seed in (410017,410029):
            cells.extend(("nominal",task,arm,seed,box) for arm in ARMS)
    with ThreadPoolExecutor(jobs) as pool:
        list(pool.map(lambda t:launch(t,work,binaries,hashes,900),cells))


def replay(work,out):
    out.mkdir(parents=True,exist_ok=True)
    freeze=json.loads((work/"freeze.json").read_text())
    cells=[];ranks=[]
    for source in sorted((work/"raw").glob("*.json")):
        r=json.loads(source.read_text());task=r["task"]
        pose=source.with_suffix(".pdbqt")
        if (sha(pose) if pose.exists() else None)!=r["pose_sha256"] or sha(source.with_suffix(".log"))!=r["log_sha256"]:
            raise ValueError(source)
        for name,h in r["inputs"].items():
            if sha(work/"inputs"/name)!=h:raise ValueError(name)
        receipt=dict(r,engine=r["arm"],task_id=task["task_id"],pose=pose.name)
        cell,modes=ep.evaluate_row(receipt,task,work/"inputs",work/"raw",
            lambda x,y:np.sqrt(np.square(y-x).sum(axis=2).mean(axis=1).min()))
        cells.append(cell);ranks.extend(modes)
    if len(cells)!=len(freeze["tasks"])*2*len(ARMS):
        raise ValueError("Missing scheduled native attempts")
    table=pd.DataFrame(cells)
    table.to_csv(out/"cells.csv",index=False)
    pd.DataFrame(ranks).to_csv(out/"ranks.csv",index=False)
    summaries=[]
    for arm in ARMS:
        sub=table[table.engine==arm] if not table.empty else table
        for block in ("all","cognate","cross"):
            rows=sub if block=="all" or sub.empty else sub[sub.task_type==block]
            vals=rows[rows.status=="ok"] if not rows.empty else rows
            entry=dict(arm=arm,cohort=block,planned=8 if block=="all" else 4,attempted=len(rows),valid=len(vals))
            if len(vals):
                for metric in ("top1_A","best3_A","best5_A","oracle_A","regret_A"):
                    entry[metric]=vals[metric].mean()
                for q in (0.25,.5,.75,.9,.95):entry["p"+str(round(100*q))+"_A"]=vals.top1_A.quantile(q)
                entry.update(severe=int(vals.severe_top1.sum()),hits=int(vals.top1_hit.sum()),
                             cpu_s=rows.cpu_s.sum(),wall_s=rows.wall_s.sum(),peak_rss_kib=rows.peak_rss_kib.max())
            summaries.append(entry)
    pd.DataFrame(summaries).to_csv(out/"summary.csv",index=False)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("work",type=Path);p.add_argument("out",type=Path)
    p.add_argument("--bins",type=Path);p.add_argument("--candidate",type=Path);p.add_argument("--jobs",type=int,default=3)
    a=p.parse_args()
    if a.bins and a.candidate:run(a.work.resolve(),a.bins,a.candidate,a.jobs)
    replay(a.work,a.out)
