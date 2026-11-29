"""Replay persistent-scout, physical-response, resource and transferable assay evidence."""
import argparse
import os
from pathlib import Path
import subprocess
import tempfile
import sys

BENCH = Path(__file__).resolve().parents[1]


def run(script, *args):
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", OPENMM_CPU_THREADS="1")
    subprocess.run([sys.executable, BENCH / script, *args], cwd=BENCH.parent, env=env, check=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--all", action="store_true", help="include inherited raw-coordinate, assay and allocation evidence")
    p.add_argument("--native", action="store_true", help="also re-evaluate full CHARMM endpoint energies and local optimizations")
    a = p.parse_args()
    if a.all:
        run("allocation_transfer/verify.py", "--all")
    run("persistent_scout/analyze.py", "--deep")
    run("persistent_scout/rerank.py")
    run("persistent_scout/donors/census.py")
    run("persistent_scout/donors/collapse.py")
    run("scout_transfer/verify.py")
    run("retinol_response/verify.py", *(["--native"] if a.native else []))
    if a.native:
        with tempfile.TemporaryDirectory() as out:
            run("retinol_response/crossover/cross.py", out)
            for name in ("cells.csv", "poses.csv"):
                assert (Path(out) / name).read_bytes() == (BENCH / "retinol_response/crossover" / name).read_bytes()
    run("scout_validation/assays.py", "verify")
    run("scout_validation/work.py", "verify")
    run("scout_validation/pairs.py")
    run("cumulative/ledger.py")
    print("Verified candidate and control search, historical regressions, registered preparation losses, paired resources, and full-pool physics.")
