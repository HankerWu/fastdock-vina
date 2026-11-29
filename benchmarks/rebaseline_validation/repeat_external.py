"""Re-run the only fully eligible external reciprocal pair and compare all native artefacts."""

import argparse
import csv
import hashlib
import json
import os
import subprocess
import sys
import tarfile
from pathlib import Path

HERE = Path(__file__).resolve().parent


def cells(path):
    with path.open() as stream:
        return {r["key"]: r for r in csv.DictReader(stream)}


def main(work, bins, candidate):
    work.mkdir(parents=True, exist_ok=False)
    inputs = work / "inputs"
    with tarfile.open(HERE / "external/inputs.tar.xz") as arc:
        arc.extractall(inputs, filter="data")
    target = "DPP4"
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1")
    run = work / "runs"
    ref = cells(HERE / "external" / target / "cells.csv")
    expected = json.loads((HERE / "builds.json").read_text())["versions"]
    observed = {}
    for role in ("candidate", "stable", "parent", "official"):
        binary = candidate if role == "candidate" else bins / role / "vina"
        assert (
            hashlib.sha256(binary.read_bytes()).hexdigest()
            == expected[role]["binary_sha256"]
        )
        subprocess.run(
            [
                sys.executable,
                HERE / "external_panel.py",
                target,
                inputs / target,
                "run",
                run,
                role,
                binary,
            ],
            check=True,
            env=env,
        )
        observed.update(cells(run / role / "cells.csv"))
    assert set(observed) == set(ref) and len(ref) == 128
    timing_fields = {"user_s", "system_s", "cpu_s", "wall_s", "peak_rss_kib"}
    for key, row in ref.items():
        assert all(
            row[k] == observed[key][k] for k in row if k not in timing_fields
        ), key
    print(
        json.dumps(
            dict(
                cells=len(ref),
                modes=sum(int(r["modes"]) for r in ref.values()),
                all_pdbqt_hashes_and_stage_counts_identical=True,
                cpu_s=sum(float(r["cpu_s"]) for r in observed.values()),
                sum_job_wall_s=sum(float(r["wall_s"]) for r in observed.values()),
                peak_rss_kib=max(int(r["peak_rss_kib"]) for r in observed.values()),
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("work", "bins", "candidate"):
        p.add_argument(key, type=lambda x: Path(x).resolve())
    main(**vars(p.parse_args()))
