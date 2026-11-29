"""Native free search, with the same-source quenched ablation."""
import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
UP = HERE.parent / "geometry_comparison/upstream/four_versions"
sys.path.insert(0, str(UP))
import run_panel as panel
from completion import archive


def execute_cell(job):
    role, binary, work, cell = job
    execute = panel.execute
    def record(cmd, log, timeout):
        if role == "quenched":
            cmd.append("--separate_hunt_chain")
        log.with_suffix(".argv.json").write_text(json.dumps(cmd, indent=2) + "\n")
        return execute(cmd, log, timeout)
    panel.execute = record
    try:
        return panel.dock(("candidate" if role == "preimage" else "stable", binary, work, cell))
    finally:
        panel.execute = execute


def run(role, binary, work, out, jobs):
    work = work.resolve()
    raw = work / "raw"
    raw.mkdir(exist_ok=False, parents=True)
    specs = list(panel.panel(work / "fixtures"))
    if role == "quenched":
        specs = [s for s in specs if s[0] in {"cognate", "reciprocal"}]
    specs.sort(key=lambda s: s[0] != "default")
    assert len(specs) == (40 if role == "quenched" else 65)
    with ProcessPoolExecutor(jobs) as pool:
        results = list(pool.map(execute_cell, [(role, binary.resolve(), raw, s) for s in specs]))
    panel.csvfile(work / "cells.csv", [r for r, _ in results])
    panel.csvfile(work / "ranks.csv", [m for _, ranks in results for m in ranks])
    (work / "binary.sha256").write_text(panel.digest(binary) + "\n")
    archive(work, out, len(specs))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("role", choices=["quenched", "preimage"])
    for arg in ["binary", "work", "out"]:
        p.add_argument(arg, type=Path)
    p.add_argument("--jobs", type=int, default=2)
    run(**vars(p.parse_args()))
