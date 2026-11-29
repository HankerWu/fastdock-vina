"""Certify both upstream sources' E/G counts against their uninstrumented release."""

import argparse
import json
from pathlib import Path
import sys
import tarfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "transition_validation/counters"))
import replay


def controls():
    for family in ("KEAP1", "USP7"):
        commands = json.loads((HERE / family / "commands.json").read_text())
        for row in replay.read(HERE / family / "cells.csv"):
            if row["arm"] in ("official", "parent"):
                yield family, dict(row, panel=family), commands[row["key"]]["argv"]


def run(build, inputs, work):
    out = HERE / "counts"
    out.mkdir()
    (work / "raw").mkdir(parents=True)
    rows = []
    for family, row, argv in controls():
        key = row["key"]
        for flag, path in (
            ("--receptor", inputs / family / row["receiver"] / "receptor.pdbqt"),
            ("--ligand", inputs / family / row["query"] / "ligand.pdbqt"),
            ("--out", work / "raw" / (key + ".pdbqt")),
        ):
            argv[argv.index(flag) + 1] = str(path)
        rows.append(replay.trial((build, work, key, row, argv[1:])))
    replay.csvfile(out / "certified.csv", rows)
    with tarfile.open(out / "raw.tar.xz", "w:xz") as tar:
        for f in sorted((work / "raw").iterdir()):
            tar.add(f, arcname=f.name)


def check():
    expected = {row["key"]: row for _, row, _ in controls()}
    observed = replay.read(HERE / "counts/certified.csv")
    assert len(observed) == len(expected) and set(expected) == {
        r["key"] for r in observed
    }
    with tarfile.open(HERE / "counts/raw.tar.xz") as tar:
        import hashlib

        for r in observed:
            key = r["key"]
            sha = hashlib.sha256(tar.extractfile(key + ".pdbqt").read()).hexdigest()
            assert (
                sha
                == expected[key]["pool_sha256"]
                == r["stock_hash"]
                == r["observer_hash"]
                and r["certified"] == "True"
            )
            values = replay.counts_from_log(
                tar.extractfile(key + ".log").read().decode(), r["cap"]
            )
            assert all(int(r[k]) == v for k, v in values.items())
    print("Certified", len(expected), "upstream probe runs")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for name in ("build", "inputs", "work"):
        p.add_argument(name, nargs="?", type=lambda x: Path(x).resolve())
    a = p.parse_args()
    if a.build:
        run(a.build, a.inputs, a.work)
    check()
