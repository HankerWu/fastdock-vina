"""Trace every registered engine/case and require byte-identical native coordinate pools."""

import argparse
import json
import os
from pathlib import Path
import shutil
from build_search_trace import ENGINES
from fixed_pools import BASE, CASES, locked_files, run


def cases(a):
    for manifest, data, root, regime in (
        (BASE / "panel/tasks.csv", a.data, a.jobs, "nominal"),
        (
            BASE / "holdout_round/inputs/tasks.csv",
            a.holdout_data,
            a.holdout_jobs,
            "prospective_nominal",
        ),
    ):
        jobs = {
            (r["task_id"], r["engine"]): r
            for r in run.rows(root / "runs.jsonl")
            if r["seed"] == 410017 and r["regime"] == regime
        }
        for t in run.rows(manifest):
            if t["task_id"] in CASES or (
                t["target"] == "SLC5A2" and t.get("arm") == "dry"
            ):
                yield t, data, root, {e: jobs[t["task_id"], e] for e in ENGINES}


def main(a):
    a.out.mkdir(parents=True)
    receipts = []
    for engine in ENGINES:
        shutil.copy(a.bins / engine / "build.json", a.out / (engine + ".build.json"))
    for task, data, root, jobs in cases(a):
        for engine, job in jobs.items():
            locked_files(task, data, job, root)
            binary = (a.bins / engine / "vina").resolve()
            out = a.out / task["task_id"] / engine
            out.mkdir(parents=True)
            os.environ["FD_SEARCH_TRACE"] = str((out / "events.tsv").resolve())
            cmd = [
                binary,
                "--ligand",
                (data / task["ligand"]).resolve(),
                "--receptor",
                (data / task["receptor"]).resolve(),
                "--out",
                "pose.pdbqt",
                *job["options"],
            ]
            stats = run.native(cmd, out, 900)
            pose = out / "pose.pdbqt"
            row = dict(
                task=task["task_id"],
                engine=engine,
                key=job["key"],
                reference_sha256=job["reference_sha256"],
                receptor_sha256=job["receptor_sha256"],
                ligand_sha256=job["ligand_sha256"],
                options=job["options"],
                native_sha256=job["pose_sha256"],
                observer_sha256=run.sha(binary),
                **stats,
                identical_pool=pose.is_file() and run.sha(pose) == job["pose_sha256"],
            )
            receipts.append(row)
            (a.out / "receipts.json").write_text(json.dumps(receipts, indent=2) + "\n")
            if stats["exit_code"] or not row["identical_pool"]:
                print(task["task_id"], engine, "observer failed")
    if len(receipts) != 30 or any(not r["identical_pool"] for r in receipts):
        raise ValueError("Incomplete observer validation; inspect retained receipts")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("out", "bins", "jobs", "data", "holdout-jobs", "holdout-data"):
        p.add_argument("--" + k, type=Path, required=True)
    main(p.parse_args())
