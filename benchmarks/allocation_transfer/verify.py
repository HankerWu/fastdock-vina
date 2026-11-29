"""Rebuild the transfer evidence from deposited structures, published coordinates and assay logs."""

import argparse
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def run(path, *args):
    subprocess.run(
        [sys.executable, str(path), *map(str, args)],
        cwd=ROOT,
        check=True,
        env=dict(
            os.environ,
            OPENBLAS_NUM_THREADS="1",
            OMP_NUM_THREADS="1",
            OPENMM_CPU_THREADS="1",
        ),
    )


def check_transfer():
    from collect import PANELS, check
    from wdr_assay import analyze

    with tempfile.TemporaryDirectory() as folder:
        tmp = Path(folder)
        with tarfile.open(HERE / "inputs.tar.xz") as arc:
            arc.extractall(tmp, filter="data")
        for panel in PANELS:
            expected = json.loads((HERE / panel / "independent.json").read_text())
            assert check(panel, tmp / panel, HERE / panel) == expected
            print(
                panel,
                expected["cells"],
                "native cells,",
                expected["published_poses"],
                "modes",
            )
        with tarfile.open(HERE / "assay/raw.tar.xz") as arc:
            arc.extractall(tmp / "assay", filter="data")
        analyze(tmp / "assay", tmp / "scores")
        for filename in ("assays.csv", "runs.csv", "pairs.csv"):
            assert (tmp / "scores" / filename).read_bytes() == (
                HERE / "assay" / filename
            ).read_bytes()
    run(HERE / "counts/replay.py", "check")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--all",
        action="store_true",
        help="include prior landscape, four-source search, fixed assays, local response, and cumulative ledger",
    )
    args = p.parse_args()
    if args.all:
        for path in (
            "landscape_reconstruction/verify.py",
            "exploration_allocation/analyze.py",
            "round_evaluation/verify.py",
            "local_response_round/verify.py",
        ):
            run(HERE.parent / path)
    check_transfer()
    if args.all:
        run(HERE.parent / "cumulative/ledger.py")
