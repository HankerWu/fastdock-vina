"""Match passive upstream E/G records to the native time calibration, including discovery."""

import argparse
from collections import defaultdict
import csv
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys
import tarfile

HERE = Path(__file__).resolve().parent
OUT = HERE / "cost"
sys.path.insert(0, str(HERE.parent / "rebaseline_validation"))
import cost


def rows():
    groups = defaultdict(list)
    with (OUT / "cells.csv").open() as stream:
        for r in csv.DictReader(stream):
            if r["arm"] in ("parent", "official"):
                group = tuple(r[k] for k in ("query", "receiver", "seed", "cap", "arm"))
                groups[group].append(r)
    for group, repeats in sorted(groups.items()):
        assert len(repeats) == 3 and len({r["pool_sha256"] for r in repeats}) == 1
        yield group, repeats[0]


def counts(data):
    values = {}
    for key in ("hunt_evals", "second_evals", "explicit_evals"):
        hits = re.findall(rb"\b" + key.encode() + rb"=(\d+)", data)
        assert len(hits) == (1 if key == "explicit_evals" else 3)
        values[key] = sum(map(int, hits))
    return values


def collect(work, binaries):
    work.mkdir(parents=True, exist_ok=False)
    cost.timing.DIRECTIONS = cost.DIRECTIONS
    fixtures = cost.timing.fixture_specs(work / "fixtures")
    data = []
    with (
        tarfile.open(OUT / "raw.tar.xz") as raw,
        tarfile.open(OUT / "upstream_observers.tar.xz", "w:xz") as arc,
    ):
        for (query, rx, seed, cap, arm), row in rows():
            key = row["key"]
            command = json.load(raw.extractfile(key + ".argv.json"))
            command[0] = str(binaries / arm / "vina")
            base = fixtures[query + "-" + rx][0]
            for flag, filename in (
                ("--ligand", base / query / "ligand.pdbqt"),
                ("--receptor", base / rx / "receptor.pdbqt"),
                ("--out", work / (key + ".pdbqt")),
            ):
                command[command.index(flag) + 1] = str(filename)
            log = work / (key + ".log")
            with log.open("wb") as stream:
                subprocess.run(
                    command, stdout=stream, stderr=subprocess.STDOUT, check=True
                )
            pdbqt = work / (key + ".pdbqt")
            assert sha256(pdbqt.read_bytes()).hexdigest() == row["pool_sha256"]
            argv = work / (key + ".json")
            argv.write_text(json.dumps(command, indent=2) + "\n")
            for file in (argv, pdbqt, log):
                arc.add(file, arcname=file.name)
            data.append(
                dict(
                    key=key,
                    arm=arm,
                    receiver=rx,
                    query=query,
                    seed=seed,
                    cap=cap,
                    matched_native_repeats=3,
                    sha256=row["pool_sha256"],
                    **counts(log.read_bytes()),
                )
            )
    cost.panel.engine.csvfile(OUT / "upstream_counts.csv", data)
    identity = {
        role: sha256((binaries / role / "vina").read_bytes()).hexdigest()
        for role in ("official", "parent")
    }
    cost.write_json(OUT / "upstream_observers.json", identity)


def check():
    expected = {r["key"]: r["pool_sha256"] for _, r in rows()}
    with (OUT / "upstream_counts.csv").open() as stream:
        certified = {r["key"]: r for r in csv.DictReader(stream)}
    assert expected.keys() == certified.keys()
    with tarfile.open(OUT / "upstream_observers.tar.xz") as tar:
        for key, digest in expected.items():
            r = certified[key]
            assert (
                digest
                == r["sha256"]
                == sha256(tar.extractfile(key + ".pdbqt").read()).hexdigest()
            )
            assert all(
                v == int(r[k])
                for k, v in counts(tar.extractfile(key + ".log").read()).items()
            )
    print(
        f"Verified E/G for {len(expected)} distinct upstream cost runs, three native repeats per run."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--collect",
        type=lambda s: Path(s).resolve(),
        nargs=2,
        metavar=("WORK", "OBSERVER_DIR"),
    )
    parser.add_argument("--panel", choices=("cost", "confirmation"), default="cost")
    args = parser.parse_args()
    OUT = HERE / args.panel
    if args.collect:
        collect(*args.collect)
    check()
