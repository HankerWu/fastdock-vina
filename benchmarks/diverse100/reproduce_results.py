"""Rebuild the 100-target structural statistics from distributed native artifacts and compare the tables."""

import argparse
import gzip
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
TABLES = (
    "cells",
    "ranks",
    "summary",
    "paired",
    "pareto",
    "schedule",
    "seed_sensitivity",
    "overview",
    "contrasts",
    "frontier",
)


def call(script, *args):
    subprocess.run([sys.executable, HERE / script, *map(str, args)], check=True)


def raw(path):
    return (
        gzip.decompress(path.read_bytes())
        if path.suffix == ".gz"
        else path.read_bytes()
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument(
        "--bins", type=Path, help="Optionally replay one native pool per configuration"
    )
    a = p.parse_args()
    a.work.mkdir(exist_ok=True, parents=True)
    jobs = a.work / "jobs"
    data = a.work / "inputs"
    computed = a.work / "evaluated"
    call("restore_panel.py", data)
    for regime in ("nominal", "native"):
        call("archive_runs.py", "restore", jobs, HERE / "structural/raw" / regime)
    call("verify_panel.py", jobs, data, *(["--bins", a.bins] if a.bins else []))
    call("run.py", "export", "--out", jobs)
    call(
        "evaluate_poses.py",
        HERE / "panel/tasks.csv",
        jobs / "runs.jsonl",
        computed,
        "--data",
        data,
        "--raw",
        jobs,
    )
    call(
        "overview.py",
        computed / "cells.csv",
        HERE / "panel/tasks.csv",
        HERE / "release/complexes.csv",
        computed,
    )
    for name in TABLES:
        expected = HERE / "structural/results" / (name + ".csv.gz")
        path = computed / (name + ".csv")
        if not path.is_file():
            path = computed / (name + ".csv.gz")
        if raw(expected) != raw(path):
            raise ValueError(f"Evaluation table differs: {name}")
    print(
        f"Reproduced {len(TABLES)} complete structural tables from native coordinates and clocks."
    )


if __name__ == "__main__":
    main()
