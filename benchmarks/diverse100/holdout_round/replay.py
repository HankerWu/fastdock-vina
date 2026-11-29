"""Verify native output archives and byte-reproduce the prospective structure and assay tables."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile

HERE=Path(__file__).resolve().parent
BASE=HERE.parent
sys.path.insert(0,str(BASE))
import archive_runs
import run
import summaries


def compare(actual, expected):
    for f in sorted(expected.glob("*.csv")):
        if (actual/f.name).read_bytes()!=f.read_bytes(): raise ValueError(str(f))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=BASE.parents[1])
    p.add_argument("--work",type=Path,help="Keep restored job caches in a new directory")
    args=p.parse_args()
    root=args.root.resolve()
    with tempfile.TemporaryDirectory() as tmp:
        work=args.work.resolve() if args.work else Path(tmp)
        if args.work: work.mkdir(parents=True,exist_ok=False)
        data=work/"data"; data.mkdir()
        with tarfile.open(HERE/"inputs/inputs.tar.xz") as t:t.extractall(data,filter="data")
        lock=json.loads((HERE/"inputs/freeze.json").read_text())
        if run.sha(HERE/"inputs/tasks.csv")!=lock["manifest_sha256"] or any(run.sha(data/k)!=v for k,v in lock["inputs"].items()):
            raise ValueError("Changed task or input coordinate")
        archive_runs.restore(work/"structure",HERE/"structure_raw")
        cmd=[sys.executable,BASE/"run.py","export","--out",work/"structure"]
        subprocess.run(cmd,check=True)
        subprocess.run([sys.executable,BASE/"evaluate_poses.py",HERE/"inputs/tasks.csv",work/"structure/runs.jsonl",work/"metrics",
                        "--data",data,"--raw",work/"structure","--benchmarks",root/"benchmarks"],check=True)
        tasks={t["task_id"]:t for t in run.rows(HERE/"inputs/tasks.csv")}
        engines={e["engine"]:e for e in run.rows(BASE/"engine_lock.csv")}
        sources=run.rows(work/"structure/runs.jsonl")
        expected_protocol=run.digest(run.encode([run.digest(run.encode([lock["metrics_sha256"],lock["protocol_sha256"]])),
                                              run.sha(HERE/"PROTOCOL.md"),run.sha(HERE/"VALIDATION.md"),run.sha(HERE/"inputs/freeze.json")]))
        for receipt in sources:
            task=tasks[receipt["task_id"]]; engine=engines[receipt["engine"]]
            fields=list(("task_id","engine","seed","regime","elf_sha256","source_commit","receptor_sha256","ligand_sha256",
                         "reference_sha256","protocol_sha256","options","timeout_s"))
            if (run.digest(run.encode({k:receipt[k] for k in fields}))!=receipt["key"] or
                receipt["source_commit"]!=engine["commit"] or receipt["elf_sha256"]!=engine["elf_sha256"] or
                receipt["protocol_sha256"]!=expected_protocol or receipt["original_freeze"]!=run.sha(HERE/"inputs/freeze.json") or
                any(receipt[k+"_sha256"]!=lock["inputs"][task[k]] for k in ("receptor","ligand","reference"))):
                raise ValueError("Mismatched signed receipt " + receipt["key"])
        if {(r["task_id"],r["engine"],r["seed"]) for r in sources}!={(t,e,410017) for t in tasks for e in engines}:
            raise ValueError("Incomplete structure grid")
        summaries.structure(work/"metrics");compare(work/"metrics",HERE/"structure_results")
        for label in ["basic","history"]:
            raw=work/(label+"_raw"); archive_runs.restore(raw,HERE/"assay"/(label+"_raw"))
            tables=work/(label+"_results")
            subprocess.run([sys.executable,BASE/"affinity/new_panel/panel.py","analyze","--root",root,
                            "--panel",HERE/"assay","--out",raw,"--results",tables,
                            *(["--history"] if label=="history" else [])],check=True)
            summaries.assay(tables);compare(tables,HERE/"assay"/label)
        print(f"Verified {len(sources)} SLC5A2 runs, two FOLH1 archives, and all released tables.")

if __name__=="__main__":
    main()
