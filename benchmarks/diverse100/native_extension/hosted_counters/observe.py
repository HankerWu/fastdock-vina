"""Measure observer work without treating an observer pose as a stock result."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
from pathlib import Path
import re
import shutil
import sys
import tarfile
import time
from types import SimpleNamespace

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
sys.path.insert(0,str(HERE.parent / "hosted"))
import hosted
sys.path.insert(0,str(BASE))
import archive_runs
import run
import verify_upstream_counts

PLAN_HASH = "0d4f2fae8a8c4568102505b266137e0ca2c75b6fb45f08870e71819cb1847856"
FIELDS = ("hunt_evals", "second_evals", "explicit_evals")
ENGINES = ("official", "parent")
REGIME = "native_observer"


def observations_setup(work):
    a, tasks, lock, inv, old = hosted.prepare(work)
    known = {}
    for path in (BASE/"upstream_counters_native", HERE.parent/"counters_repeat"):
        verify_upstream_counts.verify(path,work/"stock")
        for row in run.rows(path/"certification.csv"):
            if row["status"] == "certified":
                known[row["task_id"],row["engine"],int(row["seed"])] = row
    if run.sha(HERE/"plan.csv") != PLAN_HASH:
        raise ValueError("Changed observer plan")
    cases = {t["task_id"]:t for t in tasks}
    plan = [(r["task_id"],r["engine"],int(r["seed"]),int(r["shard"])) for r in run.rows(HERE/"plan.csv")]
    if len(plan) != 644 or len({r[:3] for r in plan})!=644:
        raise ValueError("Duplicate or incomplete observer grid")
    observer = SimpleNamespace(**vars(a))
    observer.engines = {e:dict(a.engines[e]) for e in ENGINES}
    pinned = json.loads((BASE.parent/"transition_validation/counters/binaries.json").read_text())
    bundle = json.loads((HERE/"observers.json").read_text())
    directory = work/"observers"
    directory.mkdir()
    with (directory/"engines.tar.xz").open("wb") as target:
        for p in bundle["parts"]:
            raw=(HERE/p["file"]).read_bytes()
            if len(raw)!=p["size"] or run.digest(raw)!=p["sha256"]:raise ValueError("Changed observer part")
            target.write(raw)
    if run.sha(directory/"engines.tar.xz")!=bundle["archive_sha256"]:raise ValueError("Changed observer archive")
    with tarfile.open(directory/"engines.tar.xz") as t:
        if set(t.getnames())!=set(pinned.values())|{"LICENSE"}:raise ValueError("Wrong observer bundle")
        t.extractall(directory,filter="data")
    for e,h in pinned.items():
        exe=directory/h
        if run.sha(exe)!=h:raise ValueError("Observer ELF hash mismatch")
        exe.chmod(0o755)
        observer.engines[e].update(hash=h,path=exe)
    observer.protocol_id=run.digest(run.encode([a.protocol_id,run.sha(HERE/"PROTOCOL.md"),PLAN_HASH]))
    return a,observer,cases,lock,inv,old,known,plan


def execute(observer,cases,lock,inv,cell):
    task,engine,seed=cell
    return run.run_one(cases[task],engine,seed,REGIME,[],lock,inv,observer)


def stage_counts(log):
    content=log.read_bytes()
    groups=[re.findall(rb"\b"+k.encode()+rb"=(\d+)",content) for k in FIELDS]
    if [len(vals) for vals in groups] != [8,8,1]:
        return None
    return {k:sum(map(int,vals)) for k,vals in zip(FIELDS,groups)}


def authentic(r,a,t,lock,inv,regime):
    e=r["engine"]
    seed=r["seed"]
    opts=["--cpu","1","--seed",str(seed)]
    for k in ("center_x","center_y","center_z","size_x","size_y","size_z"):opts+=["--"+k,str(t[k])]
    opts+=a.engines[e]["flags"]
    signed=dict(task_id=t["task_id"],engine=e,seed=seed,regime=regime,source_commit=a.engines[e]["commit"],
                elf_sha256=a.engines[e]["hash"],protocol_sha256=a.protocol_id,
                options=opts,timeout_s=a.timeout,**{k+"_sha256":inv[t[k]] for k in ("receptor","ligand","reference")})
    return (r["original_freeze"]==lock and r["key"]==run.digest(run.encode(signed)) and
            all(r.get(k)==v for k,v in signed.items()))


def work_shard(work,index,jobs,minutes):
    a,observer,cases,lock,inv,old,known,plan=observations_setup(work)
    output=work/"artifact"
    output.mkdir()
    observer.out=work/"controls"
    checks=[]
    for e in ENGINES:
        cell=(hosted.FIXTURE,e,run.PRIMARY_SEED)
        r=execute(observer,cases,lock,inv,cell)
        reference=known[cell]
        n=stage_counts(observer.out/r["log"])
        passed=(r["status"]=="ok" and r["pose_sha256"]==reference["stock_pose_sha256"] and
                n is not None and all(n[k]==int(reference[k]) for k in FIELDS))
        checks.append(dict(engine=e,original_stock=old[cell]["key"],observer_key=r["key"],
                           pose=r["pose_sha256"],counts=n,passed=passed))
    hosted.save(output/"controls.json",dict(host=a.host,checks=checks))
    archive_runs.pack(observer.out,output/"controls")
    if not all(r["passed"] for r in checks):
        raise RuntimeError("Cross-host stock/observer count or coordinate control mismatch")
    chunk=[r[:3] for r in plan if r[3]==index]
    pending=[cell for cell in chunk if cell not in known]
    observer.out=work/"measurements"
    observer.out.mkdir()
    stop=time.monotonic()+60*minutes
    def job(cell):
        if time.monotonic()<stop:execute(observer,cases,lock,inv,cell)
    try:
        with ThreadPoolExecutor(jobs) as pool:list(pool.map(job,pending))
    finally:
        records=[json.loads(f.read_text()) for f in observer.out.glob("jobs/*/*/receipt.json")]
        if records:archive_runs.pack(observer.out,output/"observations")
        hosted.save(output/"shard.json",dict(host=a.host,shard=index,plan_sha256=PLAN_HASH,planned=len(chunk),
                    previously_certified=len(chunk)-len(pending),attempted=len(records),
                    pending=len(pending)-len(records),attempt_status={s:sum(r["status"]==s for r in records)
                    for s in sorted({r["status"] for r in records})}))


def adjudicate(work,bundles,extra_stock):
    a,observer,cases,lock,inv,stock,known,plan=observations_setup(work)
    for folder in extra_stock:
        for f in sorted(folder.glob("jobs/*/*/receipt.json")):
            r=json.loads(f.read_text())
            if r.get("regime")!="native" or r["engine"] not in ENGINES:continue
            key=(r["task_id"],r["engine"],r["seed"])
            if not authentic(r,a,cases[key[0]],lock,inv,"native") or not run.verify_cache(folder,r):
                raise ValueError("Invalid stock receipt "+r["key"])
            if key in stock and any(stock[key][k]!=r[k] for k in ("key","status","pose_sha256")):
                raise ValueError("Conflicting stock pool; preserve both machines' raw archives: "+r["key"])
            stock.setdefault(key,r)
    observed={}
    for i,file in enumerate(sorted(bundles.rglob("observations/archive.json"))):
        root=work/("observed-"+str(i))
        archive_runs.restore(root,file.parent)
        for f in sorted(root.glob("jobs/*/*/receipt.json")):
            r=json.loads(f.read_text())
            key=(r["task_id"],r["engine"],r["seed"])
            if not authentic(r,observer,cases[key[0]],lock,inv,REGIME) or not run.verify_cache(root,r):
                raise ValueError("Invalid observer identity "+r["key"])
            n=stage_counts(root/r["log"])
            if key in observed:
                prior,previous_counts=observed[key]
                if prior["status"]!=r["status"] or prior["pose_sha256"]!=r["pose_sha256"] or n!=previous_counts:
                    raise ValueError("Conflicting observer outputs "+r["key"])
            observed.setdefault(key,(r,n))
    expected={r[:3] for r in plan}
    if set(observed)-expected:raise ValueError("Observer cell outside frozen grid")
    result=[]
    for task,e,seed,_ in plan:
        key=(task,e,seed);s=stock.get(key);o,n=observed.get(key,({},None));prior=known.get(key)
        counts={}
        if prior and not o:
            status="prior_certified"
            counts={k:int(prior[k]) for k in FIELDS}
        elif not s:status="pending_stock" if not o or o["status"]=="ok" else "observer_"+o["status"]+"_pending_stock"
        elif s["status"]!="ok":status="stock_"+s["status"]
        elif not o:status="pending_observer"
        elif o["status"]!="ok":status="observer_"+o["status"]
        elif n is None:status="invalid_stage_counts"
        elif not o.get("pose_sha256") or s["pose_sha256"]!=o["pose_sha256"]:status="pool_mismatch"
        elif prior and any(n[k]!=int(prior[k]) for k in FIELDS):status="count_mismatch"
        else:status="certified";counts=n
        result.append(dict(task=task,engine=e,seed=seed,status=status,stock_key=s["key"] if s else "",
                           stock_pose_sha256=s.get("pose_sha256") if s else "",observer_key=o.get("key",""),
                           observer_elf=o.get("elf_sha256") or (prior or {}).get("observer_sha256",""),
                           observer_pose_sha256=o.get("pose_sha256") or (prior or {}).get("observer_pose_sha256",""),
                           observer_log_sha256=o.get("log_sha256") or (prior or {}).get("log_sha256",""),
                           observer_exit=o.get("exit_code",(prior or {}).get("observer_exit_code","")),
                           observer_cpu_s=o.get("cpu_s",(prior or {}).get("observer_cpu_s","")),
                           observer_wall_s=o.get("wall_s",(prior or {}).get("observer_wall_s","")),
                           observer_peak_rss_kib=o.get("peak_rss_kib",(prior or {}).get("observer_peak_rss_kib","")),
                           **{k:counts.get(k,"") for k in FIELDS},total_eg=sum(counts.values()) if counts else ""))
    with (work/"adjudication.csv").open("w") as dest:
        w=csv.DictWriter(dest,fieldnames=list(result[0]),lineterminator="\n");w.writeheader();w.writerows(result)
    print({s:sum(r["status"]==s for r in result) for s in sorted({r["status"] for r in result})})


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("work",type=Path)
    action=p.add_mutually_exclusive_group(required=True)
    action.add_argument("--shard",type=int,choices=range(4))
    action.add_argument("--join",type=Path,help="Root of downloaded and extracted observer artifacts")
    p.add_argument("--stock",type=Path,action="append",default=[],help="Additional verified original stock cache directory")
    p.add_argument("--jobs",type=int,default=4)
    p.add_argument("--minutes",type=int,default=280)
    args=p.parse_args();work=args.work.resolve()
    work.mkdir(parents=True,exist_ok=False)
    if args.join:adjudicate(work,args.join.resolve(),[s.resolve() for s in args.stock])
    else:work_shard(work,args.shard,args.jobs,args.minutes)

if __name__=="__main__":main()
