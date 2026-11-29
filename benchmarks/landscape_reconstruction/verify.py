"""Replay the frozen research decision, including all previous-version source controls."""

import os
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent


def run(path, *args):
    subprocess.run(
        [sys.executable, BENCH / path, *args],
        cwd=BENCH.parent,
        env=dict(
            os.environ,
            OPENBLAS_NUM_THREADS="1",
            OMP_NUM_THREADS="1",
            OPENMM_CPU_THREADS="1",
        ),
        check=True,
    )


if __name__ == "__main__":
    for command in (
        ("block_validation/verify.py",),
        ("search_reconstruction_round/analyze.py",),
        ("search_reconstruction_round/regression_history.py", "check"),
        ("search_reconstruction_round/spread.py", "check"),
        ("search_reconstruction_round/routing.py", "check"),
        (
            "transition_profile/profile.py",
            "check",
            str(BENCH / "search_reconstruction_round/profile"),
            str(BENCH / "search_reconstruction_round/fixed"),
        ),
        ("physical_reference_round/check.py",),
        ("reconstruction_controls_round/verify.py",),
        ("landscape_reconstruction/maps.py", "verify", str(HERE / "maps")),
        ("landscape_reconstruction/inspect_energy.py",),
        ("landscape_reconstruction/counters.py",),
        ("landscape_reconstruction/integrate.py",),
        ("cumulative/ledger.py",),
    ):
        run(*command)
    with tempfile.TemporaryDirectory() as tmp:
        with tarfile.open(HERE / "inputs.tar.xz") as tar:
            tar.extractall(tmp, filter="data")
        for fam in ("KEAP1", "USP7"):
            run(
                "landscape_reconstruction/holdout.py",
                "--expanded",
                fam,
                Path(tmp) / fam,
                "check",
                HERE / fam,
            )
    print(
        "Verified search, force-field, blinded cross-over, external structure, assay, cost and ledger outputs."
    )
