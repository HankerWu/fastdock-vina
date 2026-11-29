"""Read upstream passive E/G counters only after replaying the exact native pool."""

import argparse
import hashlib
import json
import sys
import tarfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
sys.path.insert(0, str(BENCH / "transition_validation/counters"))
import replay


def source_rows():
    for family in ("KIF11", "PDE6D"):
        commands = json.loads((HERE / family / "commands.json").read_text())
        for r in replay.read(HERE / family / "cells.csv"):
            if r["arm"] in ("official", "parent"):
                yield family, dict(r, panel=family), list(commands[r["key"]]["argv"])


def run(build, work):
    out = HERE / "counts"
    out.mkdir(exist_ok=True)
    (work / "raw").mkdir(parents=True)
    with tarfile.open(HERE / "inputs.tar.xz") as arc:
        arc.extractall(work / "inputs", filter="data")
    rows = []
    for family, row, argv in source_rows():
        for flag, path in (
            ("--ligand", work / "inputs" / family / row["query"] / "ligand.pdbqt"),
            (
                "--receptor",
                work / "inputs" / family / row["receiver"] / "receptor.pdbqt",
            ),
            ("--out", work / "raw" / (row["key"] + ".pdbqt")),
        ):
            argv[argv.index(flag) + 1] = str(path)
        rows.append(replay.trial((build, work, row["key"], row, argv[1:])))
    replay.csvfile(out / "certified.csv", rows)
    with tarfile.open(out / "raw.tar.xz", "w:xz") as arc:
        for f in sorted((work / "raw").iterdir()):
            arc.add(f, arcname=f.name)


def check():
    out = HERE / "counts"
    expected = {r["key"]: r for _, r, _ in source_rows()}
    rows = replay.read(out / "certified.csv")
    assert len(expected) == len(rows) == 16 and {r["key"] for r in rows} == set(
        expected
    )
    with tarfile.open(out / "raw.tar.xz") as arc:
        for r in rows:
            key = r["key"]
            sha = hashlib.sha256(arc.extractfile(key + ".pdbqt").read()).hexdigest()
            assert (
                r["certified"] == "True"
                and sha
                == r["observer_hash"]
                == r["stock_hash"]
                == expected[key]["pool_sha256"]
            )
            counts = replay.counts_from_log(
                arc.extractfile(key + ".log").read().decode(), r["cap"]
            )
            assert all(int(r[k]) == v for k, v in counts.items())
    print(
        "Verified exact upstream pool and passive counters for 16 prospective processes."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path)
    parser.add_argument("--work", type=Path)
    args = parser.parse_args()
    if args.build:
        run(args.build.resolve(), args.work.resolve())
    check()
