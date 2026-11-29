"""Collect, summarize and independently reconstruct the frozen raw pose archives."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
from unittest.mock import patch

from transfer_panel import ARMS, BENCH, external_panel
from wdr_assay import write_csv

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(BENCH / "geometry_comparison/upstream/four_versions"))
import evaluate

sys.path.insert(0, str(BENCH / "transition_round"))
import scaffolds

PANELS = ("SIGMAR1", "SIGMAR1_topology", "WDR5")
COUNTS = ("hunt_evals", "second_evals", "explicit_evals")


def dump(path, value):
    path.write_text(json.dumps(value, indent=2) + "\n")


def check(panel, fixtures, result):
    family = panel.split("_")[0]
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)
        with tarfile.open(result / "raw.tar.xz") as t:
            t.extractall(tmp / "raw", filter="data")
        for name in ("cells.csv", "ranks.csv"):
            shutil.copyfile(result / name, tmp / name)
        receipt = json.loads(
            subprocess.check_output(
                [sys.executable, HERE / "verify_poses.py", family, fixtures, tmp],
                text=True,
            )
        )
        cells = evaluate.read(result / "cells.csv")
        groups = {r["arm"] for r in cells}
        assert groups == set(ARMS)
        commands = json.loads((result / "commands.json").read_text())
        assert set(commands) == {r["key"] for r in cells}
        for r in cells:
            argv = commands[r["key"]]["argv"]
            args = [v for v in argv[1:] if v != "--search_counters"]
            cfg = dict(zip(args[::2], args[1::2], strict=True))
            assert (
                cfg["--seed"] == r["seed"]
                and cfg["--max_evals"] == "12000"
                and cfg["--exhaustiveness"] == "3"
                and cfg["--num_modes"] == "9"
                and cfg["--cpu"] == "1"
            )
            assert (
                Path(cfg["--receptor"]).parent.name == r["receiver"]
                and Path(cfg["--ligand"]).parent.name == r["query"]
            )
            if r["hunt_evals"]:
                log = (tmp / "raw" / (r["key"] + ".log")).read_text()
                for k in COUNTS:
                    assert int(r[k]) == sum(
                        int(i) for i in re.findall(r"\b" + k + r"=(\d+)", log)
                    )
        return receipt


def report(panel, inputs, runs, out):
    rs = out / panel
    evaluate.collect(runs / panel, rs, arms=ARMS)
    with patch.object(
        evaluate, "ARMS", tuple(a for a in ARMS if a != "candidate") + ("candidate",)
    ):
        evaluate.summaries(rs)
    commands = {}
    for arm in ARMS:
        commands.update(json.loads((runs / panel / arm / "commands.json").read_text()))
    dump(rs / "commands.json", commands)
    dump(
        rs / "exclusions.json",
        json.loads((runs / panel / "candidate/exclusions.json").read_text()),
    )
    dump(rs / "independent.json", check(panel, inputs / panel, rs))
    # Retain original planned 3x3 square; rows with no eligible reciprocal remain visible.
    complete = []
    lookup = {
        (r["cohort"], r["arm"]): r
        for r in evaluate.read(rs / "summary.csv")
        if r["target"] == "ALL"
    }
    for cohort, planned in (("cognate", 6), ("reciprocal", 12)):
        for arm in ARMS:
            r = dict(
                lookup.get((cohort, arm), {k: "" for k in next(iter(lookup.values()))})
            )
            n = int(r["scheduled"] or 0)
            r.update(
                cohort=cohort,
                arm=arm,
                target="ALL",
                attempted=n,
                scheduled=planned,
                unprepared=planned - n,
            )
            if not n:
                r.update(empty=0, failed=0, valid=0)
            complete.append(r)
    write_csv(rs / "planned.csv", complete)


def run(inputs, runs, out):
    for panel in PANELS:
        report(panel, inputs, runs, out)
    with tarfile.open(out / "inputs.tar.xz", "w:xz") as t:
        for panel in PANELS:
            t.add(inputs / panel, arcname=panel)
    comparison = scaffolds.render(
        out / "inputs.tar.xz",
        [
            BENCH / "transition_validation/external/inputs.tar.xz",
            BENCH / "block_validation/inputs.tar.xz",
            BENCH / "landscape_reconstruction/inputs.tar.xz",
        ],
        expected_ids=("5HK1", "5HK2", "6DK1", "4QL1", "6E1Y", "6E22"),
    )
    unique = {r["pdb"]: r for r in comparison}
    write_csv(out / "scaffolds.csv", list(unique.values()))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs", type=Path)
    p.add_argument("runs", type=Path)
    a = p.parse_args()
    run(a.inputs, a.runs, HERE)
