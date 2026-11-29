"""Execute random-stream/trajectory-length transplants on the fixed reciprocal panel."""

import argparse
import csv
import hashlib
import json
import os
import re
import shutil
import sys
import tarfile
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
PANEL = HERE.parent / "geometry_comparison/upstream/four_versions"
sys.path.insert(0, str(PANEL))
import run_panel

SOLVERS = ("e7031e9", "2326430")


def run_cell(job):
    fixture, build, work, solver, mode = job
    _, _, query, receiver, _, seed, _ = fixture
    cell = f"{query['pdb']}-{receiver['pdb']}-{seed}"
    other = next(s for s in SOLVERS if s != solver)
    donor = solver if mode in ("native", "self") else other
    prefix = work / "tapes" / f"{cell}-{donor}"
    os.environ["FD_TRANSITION_TAPE"] = str(prefix)
    os.environ["FD_TRANSITION_MODE"] = {
        "native": "record",
        "self": "schedule",
        "count": "count",
        "schedule": "schedule",
    }[mode]
    out = work / "raw" / mode
    row, ranks = run_panel.dock((solver, build / solver / "bin/vina", out, fixture))
    assert row["status"] == "ok", (cell, solver, mode)
    log = (out / (row["key"] + ".log")).read_text()
    calls = [int(x) for x in re.findall(r"\bhunt_calls=(\d+)", log)]
    donor_steps = [
        (Path(str(prefix) + "." + str(i))).read_text().count("\n") for i in (1, 2, 3)
    ]
    assert len(calls) == 3 and calls == donor_steps, (
        cell,
        solver,
        mode,
        calls,
        donor_steps,
    )
    row.update(mode=mode, donor=donor, workers=",".join(map(str, calls)))
    return row, [dict(r, mode=mode) for r in ranks]


def run(work, build, jobs):
    work.mkdir(parents=True, exist_ok=False)
    fixtures = [p for p in run_panel.panel(work / "fixtures") if p[0] == "reciprocal"]
    assert len(fixtures) == 20
    (work / "tapes").mkdir()
    modes = ("native", "self", "count", "schedule")
    for mode in modes:
        (work / "raw" / mode).mkdir(parents=True)
    cells, ranks = [], []
    with ProcessPoolExecutor(jobs) as pool:
        for batch in (["native"], ["self", "count", "schedule"]):
            queue = [
                (f, build, work, s, m) for f, s, m in product(fixtures, SOLVERS, batch)
            ]
            for r, g in pool.map(run_cell, queue):
                cells.append(r)
                ranks.extend(g)
    expected = {
        r["key"]: r
        for r in csv.DictReader((PANEL / "bfgs_results/cells.csv").open())
        if r["cohort"] == "reciprocal"
    }
    for r in cells:
        if r["mode"] in ("native", "self"):
            ref = expected[r["key"]]
            for k in (
                "pool_sha256",
                "hunt_evals",
                "second_evals",
                "explicit_evals",
                "modes",
            ):
                assert str(r[k]) == ref[k], (r["key"], r["mode"], k)
    run_panel.csvfile(work / "cells.csv", cells)
    run_panel.csvfile(work / "ranks.csv", ranks)
    with tarfile.open(work / "outputs.tar.xz", "w:xz", preset=4) as tar:
        for d in ("tapes", "raw"):
            for file in sorted((work / d).rglob("*")):
                if file.is_file():
                    tar.add(file, arcname=file.relative_to(work))
    shutil.copy2(build / "builds.json", work / "builds.json")
    for s in SOLVERS:
        shutil.copy2(build / s / "build.log", work / (s + "-build.log"))
    cols = (
        "cells.csv",
        "ranks.csv",
        "builds.json",
        "outputs.tar.xz",
        "e7031e9-build.log",
        "2326430-build.log",
    )
    (work / "manifest.json").write_text(
        json.dumps(
            {f: hashlib.sha256((work / f).read_bytes()).hexdigest() for f in cols},
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for n in ("work", "build"):
        p.add_argument(n, type=Path)
    p.add_argument("--jobs", type=int, default=2)
    a = p.parse_args()
    run(a.work.resolve(), a.build.resolve(), a.jobs)
