"""Replay every prospective cell from all four exact binaries on an isolated checkout."""

import argparse
import csv
import hashlib
import json
import subprocess
import sys
import tarfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
HOLDOUT = HERE.parent / "transition_validation"


def cells(path):
    with path.open() as f:
        return {r["key"]: r for r in csv.DictReader(f)}


def repeat(work, bins, candidate):
    work.mkdir(parents=True)
    with tarfile.open(HOLDOUT / "external/inputs.tar.xz") as arc:
        arc.extractall(work / "inputs", filter="data")
    meta = json.loads((HERE / "builds.json").read_text())["versions"]
    result = {}
    for family, n in (("ADRB2", 64), ("XIAP", 16)):
        reference = cells(HOLDOUT / "external" / family / "cells.csv")
        assert len(reference) == n
        observed = {}
        for arm in ("candidate", "stable", "parent", "official"):
            binary = candidate if arm == "candidate" else bins / arm / "vina"
            assert (
                hashlib.sha256(binary.read_bytes()).hexdigest()
                == meta[arm]["binary_sha256"]
            )
            subprocess.run(
                [
                    sys.executable,
                    HOLDOUT / "holdout.py",
                    family,
                    work / "inputs" / family,
                    "run",
                    work / family,
                    arm,
                    binary,
                ],
                check=True,
                stdout=sys.stderr,
            )
            observed.update(cells(work / family / arm / "cells.csv"))
        assert set(observed) == set(reference)
        clocks = {"user_s", "system_s", "cpu_s", "wall_s", "peak_rss_kib"}
        for k, r in reference.items():
            assert all(
                observed[k][field] == r[field] for field in r if field not in clocks
            ), k
        result[family] = dict(
            cells=n,
            modes=sum(int(r["modes"]) for r in observed.values()),
            cpu_s=sum(float(r["cpu_s"]) for r in observed.values()),
            sum_job_wall_s=sum(float(r["wall_s"]) for r in observed.values()),
            peak_rss_kib=max(int(r["peak_rss_kib"]) for r in observed.values()),
            all_pools_scores_and_available_stage_counts_identical=True,
        )
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for field in ("work", "bins", "candidate"):
        p.add_argument(field, type=lambda s: Path(s).resolve())
    repeat(**vars(p.parse_args()))
