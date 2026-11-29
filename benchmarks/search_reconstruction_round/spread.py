"""Measure geometric collapse at fixed dyadic checkpoints and verify passive observation."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys
import tarfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "rebaseline_search"))
from fixed import execute_cell, panel
from evaluate import read

COUNTS = ("pool_sha256", "hunt_evals", "second_evals", "explicit_evals", "modes")


def register(row, log, reference):
    assert row["status"] == reference["status"] == "ok"
    for field in COUNTS:
        assert str(row[field]) == reference[field], (field, row[field], reference[field])
    checkpoints, worker = [], 0
    for line in log.splitlines():
        if "Population spread:" not in line:
            continue
        values = dict(entry.split("=") for entry in line.split("Population spread:", 1)[1].split())
        worker += values["proposals"] == "8"
        checkpoints.append(dict(key=row["key"], worker=worker, **values))
    assert worker == (8 if row["cohort"] == "default" else 3)
    return checkpoints


def run(binary, work, out):
    out.mkdir(parents=True, exist_ok=False)
    raw = work / "raw"
    raw.mkdir(parents=True, exist_ok=False)
    todo = [c for c in panel.panel(work / "fixtures")
            if c[0] == "default" or (c[0] == "reciprocal" and c[-2] == 85231)]
    assert len(todo) == 15
    with ProcessPoolExecutor(3) as pool:
        cells = [r for r, _ in pool.map(execute_cell, [("preimage", binary, raw, c) for c in todo])]
    panel.csvfile(out / "cells.csv", cells)
    (out / "binary.sha256").write_text(panel.digest(binary) + "\n")
    with tarfile.open(out / "logs.tar.xz", "w:xz") as tar:
        for p in sorted(raw.iterdir()):
            if p.suffix != ".pdbqt":
                tar.add(p, arcname=p.name)
    rows = check(out)
    panel.csvfile(out / "checkpoints.csv", rows)


def check(out):
    references = {r["key"]: r for r in read(HERE / "fixed/cells.csv")}
    records = []
    with tarfile.open(out / "logs.tar.xz") as tar:
        for row in read(out / "cells.csv"):
            records.extend(register(row, tar.extractfile(row["key"] + ".log").read().decode(), references[row["key"]]))
    return records


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    actions = p.add_subparsers(dest="op", required=True)
    run_p = actions.add_parser("run")
    for name in ("binary", "work", "out"):
        run_p.add_argument(name, type=lambda x: Path(x).resolve())
    actions.add_parser("check")
    kw = vars(p.parse_args())
    if kw.pop("op") == "run":
        run(**kw)
    else:
        out = HERE / "spread"
        assert [{k: str(v) for k, v in r.items()} for r in check(out)] == read(out / "checkpoints.csv")
        print("Verified all observed population trajectories against native published pools and E/G.")
