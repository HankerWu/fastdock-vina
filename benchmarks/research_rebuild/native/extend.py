"""Evaluate remaining primary-seed panel tasks, reusing nominal sentinel work."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from run import D100, launch, panel_run, prepare, sha


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args()
    work = args.work.resolve()
    tasks = panel_run.rows(D100 / "panel/tasks.csv")
    frozen = {t["task_id"] for t in prepare(work)}
    binaries = {a: args.candidate.resolve() for a in ("iid", "halton")}
    hashes = {a: sha(p) for a, p in binaries.items()}
    jobs = []
    for task in tasks:
        if task["task_id"] in frozen:
            continue
        box = [str(v) for k in ("center", "size") for axis in "xyz"
               for v in ("--" + k + "_" + axis, task[k + "_" + axis])]
        jobs.extend(("nominal", task, arm, 410017, box) for arm in binaries)
    with ThreadPoolExecutor(args.jobs) as pool:
        list(pool.map(lambda job: launch(job, work, binaries, hashes, 900), jobs))


if __name__ == "__main__":
    main()
