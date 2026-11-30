"""One same-recipe, 900-second retry for the pre-registered MCL1 early timeout."""
import argparse
from datetime import datetime, timezone
import json
import os
import sys
import time
from pathlib import Path

from empirical import calculate

KEY = "ec7aa3b40fe5128328ea22425ebbc9837f5867b49a32c4fe6ad4ecaa3d596fdf"
REGISTRATION = "71b0f4ccfa145cf846ded92e485f003d040e6b077d4a894a00935becadf95f0b"


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for n in ("repo","work","first","out","protocol"):
        p.add_argument(n,type=Path)
    a=p.parse_args()
    d=a.repo.resolve()/"benchmarks/diverse100"
    sys.path.insert(0,str(d/"native_extension/hosted"))
    import hosted
    import archive_runs
    from run import sha,verify_cache
    if sha(a.protocol)!=REGISTRATION:
        raise ValueError("Registration digest changed")
    record=a.first/"jobs"/KEY[:2]/KEY/"receipt.json"
    old=json.loads(record.read_text())
    if not (old["status"]=="timeout" and old["key"]==KEY and old["timeout_s"]==900
            and old["seed"]==410017 and old["engine"]=="early" and verify_cache(a.first,old)):
        raise ValueError("Source record differs from the registered first attempt")
    work=a.work.resolve()
    work.mkdir(exist_ok=False)
    config,tasks,lock,inventory,_=hosted.prepare(work)
    while True:
        completed=sum(1 for path in a.first.glob("jobs/*/*/receipt.json") if len(path.parent.name)==64)
        if completed>=167:
            break
        time.sleep(10)
    allowed=sorted(os.sched_getaffinity(0))
    cpu=allowed[0]
    os.sched_setaffinity(0,{cpu})
    host=dict(config.host,provider="local_retry",instance="research_rebuild_mcl1_retry",workers=1,
              logical_cpu=cpu,first_attempt_count_at_start=completed,
              affinity_before=allowed,load_at_start=list(os.getloadavg()),
              started_utc=datetime.now(timezone.utc).isoformat())
    config.host=host
    config.out=work/"new"
    task, = [t for t in tasks if t["task_id"]==old["task_id"]]
    r=hosted.native(config,task,old["engine"],old["seed"],lock,inventory)
    if r["key"]!=old["key"] or r["options"]!=old["options"] or r["elf_sha256"]!=old["elf_sha256"]:
        raise ValueError("Retry recipe drift")
    a.out.mkdir(parents=True,exist_ok=False)
    archive_runs.pack(config.out,a.out/"raw",shard_size=180000)
    cells,modes=calculate(d,work/"inputs",config.out)
    cells.to_csv(a.out/"cells.csv",index=False)
    modes.to_csv(a.out/"ranks.csv",index=False)
    fields=("key","engine","seed","task_id","source_commit","elf_sha256","timeout_s","status","exit_code",
            "cpu_s","wall_s","peak_rss_kib","published_n","hunt_evals","second_evals","explicit_evals",
            "pose_sha256","log_sha256")
    detail={lab:{k:row.get(k) for k in fields} for lab,row in (("first",old),("retry",r))}
    detail.update(protocol_sha256=REGISTRATION,host=host,completed_utc=datetime.now(timezone.utc).isoformat())
    (a.out/"comparison.json").write_text(json.dumps(detail,indent=2)+"\n")


def verify():
    p=argparse.ArgumentParser(description="Replay sealed original and repeat records without launching docking")
    for n in ("repo","inputs","first","retry","publication"):
        p.add_argument(n,type=Path)
    a=p.parse_args(sys.argv[2:])
    d=a.repo.resolve()/"benchmarks/diverse100"
    sys.path.insert(0,str(d))
    from run import sha, verify_cache
    comp=json.loads((a.publication/"comparison.json").read_text())
    records={}
    for phase, root in (("first",a.first),("retry",a.retry)):
        rec=json.loads((root/"jobs"/KEY[:2]/KEY/"receipt.json").read_text())
        if rec["key"]!=KEY or not verify_cache(root,rec) or any(rec.get(k)!=v for k,v in comp[phase].items()):
            raise ValueError(f"Unverified {phase} receipt")
        records[phase]=rec
    fixed=("engine","task_id","seed","source_commit","elf_sha256","ligand_sha256","receptor_sha256",
           "reference_sha256","options","protocol_sha256","timeout_s","regime")
    if any(records["first"][k]!=records["retry"][k] for k in fixed) or records["retry"]["timeout_s"]!=900:
        raise ValueError("Scientific recipe differs on the repeat")
    host=comp["host"]
    if (host!=records["retry"]["host"] or host["logical_cpu"]!=min(host["affinity_before"])
            or sha(a.publication.parent/"RETRY.md")!=REGISTRATION):
        raise ValueError("Repeat host or registered protocol differs")
    if comp["first"]["status"]!="timeout" or comp["protocol_sha256"]!=REGISTRATION or host["first_attempt_count_at_start"]<167:
        raise ValueError("Retry registration or trigger mismatch")
    cells,modes=calculate(d,a.inputs,a.retry)
    for name, table in (("cells",cells),("ranks",modes)):
        if table.to_csv(index=False)!=(a.publication/(name+".csv")).read_text():
            raise ValueError(f"Retry {name} differs")


if __name__=="__main__":
    if sys.argv[1:2]==["verify"]:
        verify()
    else:
        main()
