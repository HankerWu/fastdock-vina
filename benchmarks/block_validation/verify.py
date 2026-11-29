"""Offline verification of raw historical, structural, affinity and fixed-score evidence."""

import csv
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
ROOT = BENCH.parent


def run(script, *args):
    subprocess.run(
        [sys.executable, BENCH / script, *args],
        cwd=ROOT,
        check=True,
        env=dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1"),
    )


def main():
    assert (
        subprocess.check_output(
            ["git", "-C", ROOT, "rev-parse", "HEAD:src"], text=True
        ).strip()
        == "eda07a749c7ddee37142e57976ff8fa509860d0c"
    )
    run("optimizer_transition_audit/source_controls.py", "verify", HERE / "history")
    with (HERE / "history/cells.csv").open() as stream:
        pools = {
            row["key"] + ".pdbqt": row["pool_sha256"] for row in csv.DictReader(stream)
        }
    with tarfile.open(HERE / "history/poses.tar.xz") as arc:
        assert len(pools) == 200 and set(arc.getnames()) == set(pools)
        for name, sha in pools.items():
            assert hashlib.sha256(arc.extractfile(name).read()).hexdigest() == sha
    run("round_search_nov29/analyze.py")
    run("round_search_nov29/check_tape.py")
    run(
        "transition_profile/profile.py",
        "check",
        BENCH / "round_search_nov29/profile",
        BENCH / "round_search_nov29/fixed",
    )
    run("round_score_nov29/verify.py")
    run("round_affinity_nov29/analyze.py")
    run("round_affinity_nov29/counters.py")
    run("round_affinity_nov29/repeat_extra.py")
    with tempfile.TemporaryDirectory() as tmp:
        with tarfile.open(HERE / "inputs.tar.xz") as arc:
            arc.extractall(tmp, filter="data")
        for fam in ("KIF11", "PDE6D"):
            run(
                "block_validation/holdout.py", fam, Path(tmp) / fam, "check", HERE / fam
            )
    run("block_validation/holdout.py", "check-cost", HERE / "cost")
    run("block_validation/count_external.py")
    run("block_validation/rebuild/check.py")
    run("block_validation/regression.py", "check")
    run("block_validation/aggregate.py")
    run("cumulative/ledger.py")
    print(
        "Verified all four-source and factorial evidence, including scheduled preparation exclusions."
    )


if __name__ == "__main__":
    main()
