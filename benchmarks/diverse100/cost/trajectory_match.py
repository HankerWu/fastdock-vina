"""Fit and verify native process-CPU matched trajectory counts on frozen tasks."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import os
from pathlib import Path
import statistics
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
ROLES = ("official","parent","stable","de")
GROUPS = ("protease","GPCR","nuclear_receptor")
VERIFY = (771509,771517)


def sha(p):
    with p.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def save(path,obj):
    tmp=path.with_suffix(".part")
    tmp.write_text(json.dumps(obj,indent=2)+"\n")
    tmp.replace(path)


def read_csv(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def select(tasks):
    selected = []
    for group in GROUPS:
        cases=[r for r in tasks if r["family"]==group and r["task_type"]=="cognate"]
        fresh=[r for r in cases if r["split"] in ("new_development","new_validation")]
        eligible=fresh or [r for r in cases if r["split"]=="historical_exposure"]
        if eligible:
            selected.append(min(eligible,key=lambda r:hashlib.sha256(r["task_id"].encode()).hexdigest()))
    return selected


def launch(t,role,seed,traj,rep,stage,ctx):
    path = ctx.work/"raw"/t["task_id"]/stage/f"{role}-{seed}-{traj}"
    path.mkdir(parents=True,exist_ok=True)
    pose=path/f"{rep}.pdbqt"
    log=path/f"{rep}.log"
    receipt=path/f"{rep}.json"
    opts=["--cpu","1","--seed",str(seed),"--max_evals","12000","--exhaustiveness",str(traj),
          "--num_modes","9","--energy_range","100"]
    for axis in "xyz":
        for key in ("size","center"):
            opts.extend(["--"+key+"_"+axis,str(t[key+"_"+axis])])
    cmd=[ctx.bins[role],"--receptor",str(ctx.data/t["receptor"]),"--ligand",str(ctx.data/t["ligand"]),
         *opts,"--out",str(pose)]
    spec=dict(elf_sha256=ctx.ident[role],task_id=t["task_id"],manifest_sha256=ctx.manifest_hash,
              input_lock_sha256=ctx.freeze_hash,stage=stage,role=role,seed=seed,traj=traj,rep=rep,command=cmd)
    spec.update(getattr(ctx, "run_identity", {}))
    prior=json.loads(receipt.read_text()) if receipt.exists() else {}
    if prior:
        intact=all(prior.get(k)==v for k,v in spec.items())
        intact &= log.is_file() and prior["log_sha256"]==sha(log)
        intact &= (not prior["pose_sha256"] and not pose.exists()) or (pose.is_file() and prior["pose_sha256"]==sha(pose))
        if not intact:
            raise ValueError(f"Changed calibration cache: {receipt}")
        return prior
    pose.unlink(missing_ok=True)
    start=time.monotonic()
    with log.open("w") as stream:
        proc=subprocess.Popen(cmd,stdout=stream,stderr=subprocess.STDOUT)
        _,status,usage=os.wait4(proc.pid,0)
        proc.returncode=os.waitstatus_to_exitcode(status)
    result=dict(**spec,returncode=proc.returncode,cpu_s=usage.ru_utime+usage.ru_stime,
                wall_s=time.monotonic()-start,peak_rss_kib=usage.ru_maxrss,
                core=next(iter(os.sched_getaffinity(0))),log_sha256=sha(log),
                pose_sha256=sha(pose) if pose.exists() else None,
                pose=str(pose.relative_to(ctx.work)))
    save(receipt,result)
    return result


def summary(rows):
    times=[x["cpu_s"] for x in rows]
    hashes={x["pose_sha256"] for x in rows}
    return dict(median=statistics.median(times),spread=max(times)/min(times),
                cpu_s=times,identical=all(x["returncode"]==0 for x in rows) and len(hashes)==1 and None not in hashes)


def fit(t,ctx):
    core=t["_core"]
    os.sched_setaffinity(0,{core})
    for role in ROLES:
        launch(t,role,getattr(ctx, "warm_seed", 771499),1,0,"warm",ctx)
    def probe(role,quota):
        rows=[launch(t,role,getattr(ctx, "fit_seed", 771503),quota,r,"fit",ctx) for r in range(3)]
        return {"exhaustiveness":quota,**summary(rows)}
    anchor=probe("official",4)
    arms={"official":dict(exhaustiveness=4 if anchor["identical"] else None,points=[anchor])}
    for role in ROLES[1:]:
        quota=4
        points=[]
        allocation=None
        while 1<=quota<=128 and anchor["identical"]:
            pt=probe(role,quota)
            points.append(pt)
            if not pt["identical"]:
                break
            if pt["median"]==anchor["median"]:
                allocation=quota
                break
            if len(points)>1:
                prev=points[-2]
                if (prev["median"]-anchor["median"])*(pt["median"]-anchor["median"])<=0:
                    allocation=round(prev["exhaustiveness"]+(quota-prev["exhaustiveness"])
                                     *(anchor["median"]-prev["median"])/(pt["median"]-prev["median"]))
                    break
            quota=quota*2 if pt["median"]<anchor["median"] else quota//2
        arms[role]=dict(exhaustiveness=allocation,points=points)
    return t["task_id"],dict(core=core,arms=arms)


def confirm(t,ctx):
    frozen=ctx.choices[t["task_id"]]
    os.sched_setaffinity(0,{frozen["core"]})
    outcomes={}
    for seed in getattr(ctx, "confirm_seeds", VERIFY):
        active=[r for r in ROLES if frozen["arms"][r]["exhaustiveness"] is not None]
        runs={r:[] for r in active}
        for rep in range(3):
            for r in active[rep:]+active[:rep]:
                runs[r].append(launch(t,r,seed,frozen["arms"][r]["exhaustiveness"],rep,"verify",ctx))
        metrics={r:summary(rs) for r,rs in runs.items()}
        out={}
        for r in ROLES:
            if r not in metrics or "official" not in metrics:
                out[r]=dict(matched=False,reason="no discovery allocation")
                continue
            actual,ref=metrics[r],metrics["official"]
            ratio=actual["median"]/ref["median"]
            matched=all(x["identical"] and x["spread"]<=1.25 for x in (actual,ref)) and .8<=ratio<=1.25
            out[r]=dict(**actual,ratio_to_official=ratio,matched=matched,
                        exhaustiveness=frozen["arms"][r]["exhaustiveness"],pose=runs[r][0]["pose"])
        outcomes[str(seed)]=out
    return t["task_id"],outcomes


def score(ctx,tasks,out):
    sys.path.insert(0,str(ctx.repo/"benchmarks/diverse100"))
    from evaluate_poses import references,models
    sys.path.insert(0,str(ctx.repo/"benchmarks/receptor_linkage/aurora"))
    from pose_probe import mapped_rmsd
    rows=[]
    for task in tasks:
        serials,xyz=references(ctx.data/task["reference"])
        for seed,arms in out[task["task_id"]].items():
            for arm,measure in arms.items():
                row=dict(task_id=task["task_id"],target=task["target"],category=task["family"],split=task["split"],
                         seed=seed,role=arm,paired_matched=int(measure["matched"]),
                         three_baselines_matched=int(all(arms[r]["matched"] for r in ROLES[:3])))
                if "pose" in measure:
                    pool=ctx.work/measure["pose"]
                    errors=[float(mapped_rmsd(coords,xyz)) for _,_,coords in models(pool,serials)] if pool.exists() else []
                    row.update(exhaustiveness=measure["exhaustiveness"],median_cpu_s=measure["median"],
                               repeat_max_min=measure["spread"],vs_official=measure["ratio_to_official"],
                               modes=len(errors),top1_A=errors[0] if errors else "",oracle_A=min(errors) if errors else "")
                rows.append(row)
    with (ctx.work/"cells.csv").open("w") as stream:
        fields=list(dict.fromkeys(k for r in rows for k in r))
        writer=csv.DictWriter(stream,fieldnames=fields,lineterminator="\n")
        writer.writeheader();writer.writerows(rows)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage",choices=["fit","verify","score"])
    p.add_argument("--repo",type=Path,default=HERE.parents[2])
    for name in ("manifest","data","lock","bins","work"):
        p.add_argument("--"+name,type=Path,required=True)
    options=p.parse_args()
    options.work=options.work.resolve()
    options.data=options.data.resolve()
    options.work.mkdir(parents=True,exist_ok=True)
    options.manifest_hash=sha(options.manifest)
    options.freeze_hash=sha(options.lock)
    lock=json.loads(options.lock.read_text())
    if lock["manifest_sha256"]!=options.manifest_hash:
        raise ValueError("Manifest disagrees with freeze")
    binaries=json.loads(options.bins.read_text())
    registry={r["engine"]:r for r in read_csv(options.repo/"benchmarks/diverse100/engine_lock.csv")}
    options.ident={r:sha(Path(binaries[r])) for r in ROLES}
    options.bins=binaries
    if any(options.ident[r]!=registry[r]["elf_sha256"] for r in ROLES):
        raise ValueError("Binary does not match source registry")
    tasks=select(read_csv(options.manifest))
    if not tasks:
        raise ValueError("No eligible calibration cases")
    for t in tasks:
        for role in ("receptor","ligand","reference"):
            if sha(options.data/t[role])!=lock["inputs"][t[role]]:
                raise ValueError(f"Input changed: {t['task_id']} {role}")
    frozen=options.work/"allocations.json"
    if options.stage=="fit":
        if frozen.exists():
            raise ValueError("Allocation already frozen")
        cores=sorted(os.sched_getaffinity(0))
        if len(cores)<len(tasks):
            raise ValueError("One core per selected task is required")
        for t,c in zip(tasks,cores):
            t["_core"]=c
        save(options.work/"selected.json",dict(manifest_sha256=options.manifest_hash,lock_sha256=options.freeze_hash,
                                                engines=options.ident,tasks=tasks))
        with ThreadPoolExecutor(max_workers=len(tasks)) as pool:
            choices=dict(pool.map(lambda t:fit(t,options),tasks))
        save(frozen,choices)
    elif options.stage=="verify":
        options.choices=json.loads(frozen.read_text())
        with ThreadPoolExecutor(max_workers=len(tasks)) as pool:
            out=dict(pool.map(lambda t:confirm(t,options),tasks))
        save(options.work/"confirmation.json",out)
        score(options,tasks,out)
    else:
        score(options,tasks,json.loads((options.work/"confirmation.json").read_text()))


if __name__=="__main__":
    main()
