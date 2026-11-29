"""Build both untouched historical trees and reconcile their pools against both factorial endpoints."""

import argparse
import csv
import io
import json
import shutil
import subprocess
import tarfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from build import REVISIONS, digest, git
from factor import BASELINE, HERE, run_panel, seeds
from measure import check_cost_counts


def build(work, boost, jobs):
    work.mkdir(parents=True, exist_ok=False)
    info = []
    for rev in REVISIONS:
        arm = rev[:7]
        src = work / arm / "source"
        src.mkdir(parents=True)
        with tarfile.open(
            fileobj=io.BytesIO(git("archive", rev, "src", "tools/build.py"))
        ) as tar:
            tar.extractall(src, filter="data")
        argv = [
            "python",
            str(src / "tools/build.py"),
            "--boost-prefix",
            str(boost),
            "--jobs",
            str(jobs),
            "--output-dir",
            str(work / arm / "bin"),
        ]
        with (work / arm / "build.log").open("w") as log:
            subprocess.run(argv, stdout=log, stderr=subprocess.STDOUT, check=True)
        info.append(
            {
                "rev": rev,
                "src_tree": git("rev-parse", rev + ":src").decode().strip(),
                "binary_sha256": digest(work / arm / "bin/vina"),
                "build_log_sha256": digest(work / arm / "build.log"),
                "argv": argv,
            }
        )
    (work / "builds.json").write_text(json.dumps(info, indent=2) + "\n")


def execute(work, bins, jobs):
    work.mkdir(parents=True, exist_ok=False)
    (work / "raw").mkdir()
    fixtures = [f for f in run_panel.panel(work / "fixtures") if f[0] == "reciprocal"]
    new = [(*f[:5], seed, f[6]) for f in fixtures if f[5] == 85231 for seed in seeds()]
    queue = [
        (arm, bins / arm / "bin/vina", work / "raw", f)
        for f in fixtures + new
        for arm in BASELINE.values()
    ]
    with ProcessPoolExecutor(jobs) as pool:
        runs = list(pool.map(run_panel.dock, queue))
    rows = [r for r, _ in runs]
    assert len(rows) == 200 and all(r["status"] == "ok" for r in rows)
    run_panel.csvfile(work / "cells.csv", rows)
    with tarfile.open(work / "logs.tar.xz", "w:xz", preset=4) as archive:
        for log in sorted((work / "raw").glob("*.log")):
            archive.add(log, arcname=log.name)
    shutil.copyfile(bins / "builds.json", work / "builds.json")
    for arm in BASELINE.values():
        shutil.copyfile(bins / arm / "build.log", work / (arm + "-build.log"))


def verify(work):
    source_rows = list(csv.DictReader((work / "cells.csv").open()))
    actual = {r["key"]: r for r in source_rows}
    expected = {}
    for directory in ("factors", "new_seeds"):
        with (HERE / directory / "cells.csv").open() as inp:
            for r in csv.DictReader(inp):
                if r["mode"] in BASELINE:
                    assert r["key"] not in expected
                    expected[r["key"]] = r
    assert len(actual) == len(source_rows) == 200 and actual.keys() == expected.keys()
    verified = set()
    with tarfile.open(work / "logs.tar.xz") as logs:
        for item in logs:
            if not item.isfile():
                continue
            k = item.name.removesuffix(".log")
            assert k not in verified
            verified.add(k)
            row = actual[k]
            check_cost_counts(logs.extractfile(item).read().decode(), row)
            ref = expected[k]
            for field in (
                "pool_sha256",
                "hunt_evals",
                "second_evals",
                "explicit_evals",
                "modes",
            ):
                assert row[field] == ref[field], (k, field)
            if (work / "raw").is_dir():
                assert digest(work / "raw" / (k + ".pdbqt")) == ref["pool_sha256"]
    assert verified == actual.keys()
    return {
        "cells": len(verified),
        "fixed": 40,
        "new_streams": 160,
        "matched_pools_and_all_three_stage_counts": 200,
        "modes": sum(int(r["modes"]) for r in source_rows),
        "cpu_s": sum(float(r["cpu_s"]) for r in source_rows),
        "summed_job_wall_s": sum(float(r["wall_s"]) for r in source_rows),
        "peak_rss_kib": max(int(r["peak_rss_kib"]) for r in source_rows),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="action", required=True)
    for action in ("build", "run", "verify"):
        q = sub.add_parser(action)
        q.add_argument("work", type=Path)
        if action == "build":
            q.add_argument("boost", type=Path)
        if action == "run":
            q.add_argument("binaries", type=Path)
        if action != "verify":
            q.add_argument("--jobs", type=int, default=2)
    a = p.parse_args()
    w = a.work.resolve()
    if a.action == "build":
        build(w, a.boost.resolve(), a.jobs)
    else:
        if a.action == "run":
            execute(w, a.binaries.resolve(), a.jobs)
        report = json.dumps(verify(w), indent=2) + "\n"
        if a.action == "run":
            (w / "verified.json").write_text(report)
        else:
            assert (w / "verified.json").read_text() == report
        print(report, end="")
