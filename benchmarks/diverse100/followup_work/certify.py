"""Audit every native extension run and certify upstream work against its original coordinates."""
import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import re
import sys
import tarfile
from types import SimpleNamespace

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
sys.path.insert(0,str(BASE))
import archive_runs
import run
import upstream_telemetry as observer

hold = BASE/"holdout_round"
ki = hold/"assay"
brd = BASE/"affinity/bd2_extension"
ca = BASE/"neutron_round"
SOURCES = {
    "SLC5A2": (hold/"inputs/tasks.csv",hold/"inputs/inputs.tar.xz",[hold/"structure_raw"]),
    "FOLH1": (ki/"freeze.json",ki/"inputs.tar.xz",[ki/"basic_raw",ki/"history_raw"]),
    "BRD4_BD2": (brd/"freeze.json",brd/"inputs.tar.xz",[brd/"basic/raw",brd/"history/raw"]),
    "CA2": (ca/"tasks.csv",ca/"inputs.tar.xz",[ca/"raw"]),
}
FIELDS = ("hunt_evals","second_evals","explicit_evals")

def counts(log, options):
    text=log.read_text()
    n=int(options[options.index("--exhaustiveness")+1]) if "--exhaustiveness" in options else 8
    groups=[re.findall(r"\b"+field+r"=(\d+)",text) for field in FIELDS]
    if [len(vals) for vals in groups]!=[n,n,1]:
        raise ValueError(f"Invalid trajectory/stage count in {log}")
    return {field:sum(map(int,vals)) for field,vals in zip(FIELDS,groups)}

def write(path,rows):
    with path.open("w") as stream:
        fields = ["cohort", *sorted({k for r in rows for k in r} - {"cohort"})]
        writer=csv.DictWriter(stream,fieldnames=fields,lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("work",type=Path)
    p.add_argument("--build",type=Path,help="Authenticated observer build directory with official/vina and parent/vina")
    p.add_argument("--verify",action="store_true",help="Use published observer receipts/logs and compare tables byte for byte")
    args=p.parse_args()
    work=args.work.resolve();work.mkdir(exist_ok=True,parents=True)
    cache=work/"observer";cache.mkdir(exist_ok=True)
    fingerprints=json.loads((BASE.parent/"transition_validation/counters/binaries.json").read_text())
    engines={r["engine"]:r for r in run.rows(BASE/"engine_lock.csv")}
    if args.verify:
        with tarfile.open(HERE/"observer.tar.xz") as t:t.extractall(cache,filter="data")
    elif not args.build or any(run.sha(args.build/e/"vina")!=h for e,h in fingerprints.items()):
        raise ValueError("Provide the authenticated official/parent observer builds")
    rows=[]; certificates=[]; seen=set()
    for cohort,(manifest,input_archive,raw_archives) in SOURCES.items():
        expected={r["task_id"]:r for r in run.rows(manifest)}
        data=work/cohort/"inputs";data.mkdir(parents=True,exist_ok=True)
        with tarfile.open(input_archive) as t:t.extractall(data,filter="data")
        raw=work/cohort/"stock"
        for archive in raw_archives:archive_runs.restore(raw,archive)
        for receipt_file in sorted(raw.glob("jobs/*/*/receipt.json")):
            r=json.loads(receipt_file.read_text())
            t=expected[r["task_id"]];engine=engines[r["engine"]];key=r["key"]
            ident=(cohort,r["task_id"],r["engine"],r["seed"])
            if ident in seen:raise ValueError("Duplicate cohort/task/engine/seed")
            seen.add(ident)
            signed = {k:r[k] for k in ("task_id","engine","seed","regime","elf_sha256","source_commit",
                                      "receptor_sha256","ligand_sha256","reference_sha256","protocol_sha256",
                                      "options","timeout_s")}
            if (run.digest(run.encode(signed))!=key or engine["commit"]!=r["source_commit"] or engine["elf_sha256"]!=r["elf_sha256"] or
                any(run.sha(data/t[k])!=r[k+"_sha256"] for k in ("receptor","ligand","reference")) or
                not run.verify_cache(raw,r)):
                raise ValueError("Stock source, input or native payload mismatch "+key)
            share=dict(cohort=cohort,task=r["task_id"],engine=r["engine"],seed=r["seed"],stock_key=key,
                       binary_sha256=r["elf_sha256"],stock_pose_sha256=r["pose_sha256"],stock_cpu_s=r["cpu_s"])
            if r["status"]!="ok":
                rows.append(dict(**share,status="stock_"+r["status"]));continue
            if r["engine"] not in fingerprints:
                n=counts(raw/r["log"],r["options"])
                if any(r[k]!=v for k,v in n.items()):raise ValueError("Native receipt count mismatch "+key)
                rows.append(dict(**share,status="native_log",**n,total_eg=sum(n.values())))
                continue
            if args.verify:
                v=json.loads((cache/key/"receipt.json").read_text())
            else:
                v=observer.replay(SimpleNamespace(stock=raw,data=data,cache=cache),t,r,(args.build/r["engine"]/"vina").resolve())
            if (v["key"]!=key or v["engine"]!=r["engine"] or v["stock_elf_sha256"]!=r["elf_sha256"] or
                v["source_commit"]!=r["source_commit"] or v["observer_sha256"]!=fingerprints[r["engine"]] or
                v["stock_pose_sha256"]!=r["pose_sha256"] or v["log_sha256"]!=run.sha(cache/key/"native.log")):
                raise ValueError("Observer identity or log mismatch "+key)
            certified=v["status"]=="certified"
            if certified:
                n=counts(cache/key/"native.log",r["options"])
                if (v["observer_exit_code"] or v["observer_timed_out"] or v["observer_pose_sha256"]!=r["pose_sha256"] or
                    any(v[k]!=n[k] for k in FIELDS)):raise ValueError("Invalid observer certificate "+key)
            else:
                if v["observer_pose_sha256"] and run.sha(cache/key/"pose.pdbqt")!=v["observer_pose_sha256"]:
                    raise ValueError("Lost mismatched output "+key)
                n={k:None for k in FIELDS}
            certificates.append(dict(cohort=cohort,**v))
            rows.append(dict(**share,status=v["status"],**n,total_eg=sum(n.values()) if certified else None))
    seeds_by_cohort = {"SLC5A2": {410017}, "FOLH1": {410017, 410029},
                       "BRD4_BD2": {410017, 410029}, "CA2": {410017, 410029}}
    schedule = {(name, t["task_id"], engine, seed)
                for name, (manifest, _, _) in SOURCES.items() for t in run.rows(manifest)
                for engine in engines for seed in seeds_by_cohort[name]}
    if len(schedule)!=682 or seen != schedule:
        raise ValueError(f"Incomplete grid: {len(schedule-seen)} missing and {len(seen-schedule)} unexpected")
    out=work/"tables" if args.verify else HERE
    out.mkdir(exist_ok=True)
    rows.sort(key=lambda x:(x["cohort"],x["task"],x["engine"],x["seed"]))
    certificates.sort(key=lambda x:(x["cohort"],x["task_id"],x["engine"],x["seed"]))
    write(out/"work.csv",rows)
    write(out/"certification.csv",certificates)
    totals = []
    for name in SOURCES:
        for engine in sorted(engines):
            jobs = [r for r in rows if r["cohort"]==name and r["engine"]==engine]
            verified = [r for r in jobs if r.get("total_eg") is not None]
            totals.append({"cohort":name, "engine":engine, "native_jobs":len(jobs),
                           "available_jobs":len(verified), "native_cpu_s":sum(r["stock_cpu_s"] for r in jobs),
                           **{k:sum(r[k] for r in verified) for k in (*FIELDS,"total_eg")}})
    write(out/"summary.csv",totals)
    if args.verify:
        for name in ("work.csv","certification.csv","summary.csv"):
            if (out/name).read_bytes()!=(HERE/name).read_bytes():raise ValueError("Different "+name)
    else:
        with tarfile.open(HERE/"observer.tar.xz","w:xz") as tar:
            for v in certificates:
                folder=cache/v["key"]
                for f in sorted(folder.iterdir()):archive_runs.add(tar,v["key"]+"/"+f.name,f.read_bytes())
    print({cohort:dict(Counter(r["status"] for r in rows if r["cohort"]==cohort)) for cohort in SOURCES},flush=True)

if __name__=="__main__":main()
