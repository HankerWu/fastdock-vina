"""Rebuild historical diagnostics from their archived inputs in a fresh directory."""
import argparse
import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
BENCH = ROOT / "benchmarks"
FK = "affinity_conditioning"
EX = "affinity_exchange"
MG = "research_rebuild/mgam/anchor"
RB = "research_rebuild/physics"


def run(work, receipt):
    work.mkdir(parents=True, exist_ok=False)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               OPENMM_CPU_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
    results = {"base_inputs_from": "907acd1f3cbbda6ff311639ecbcb2db035b23167",
               "python": sys.version.split()[0], "steps": [], "byte_identical": {}}

    def record():
        receipt.write_text(json.dumps(results, indent=2) + "\n")

    def step(script, *args):
        argv = [sys.executable, str(BENCH / script), *map(str, args)]
        start = time.monotonic()
        job = subprocess.run(argv, cwd=ROOT, env=env, capture_output=True, text=True)
        def display(arg):
            return arg.replace(str(work), "$WORK").replace(str(ROOT) + "/", "")
        results["steps"].append(dict(script=script, args=[display(str(a)) for a in args],
                                     status=job.returncode, wall_s=round(time.monotonic()-start, 3),
                                     stdout=display(job.stdout.strip()), stderr=display(job.stderr.strip())))
        record()
        job.check_returncode()

    def check(folder, dest, names):
        for name in names.split():
            data = (work / dest / name).read_bytes()
            expected = BENCH / folder / "results" / name
            if data != expected.read_bytes():
                raise ValueError(f"Different replay: {expected}")
            results["byte_identical"][str(expected.relative_to(ROOT))] = hashlib.sha256(data).hexdigest()
        record()

    step("cumulative/source/verify.py")
    step(FK + "/replay.py", work/"fk")
    step(FK + "/verify.py", work/"fk/poses.csv", work/"fk/independent.json")
    step(FK + "/repair_audit.py", work/"fk")
    check(FK, "fk", "first.csv poses.csv summary.csv validation_repair.csv independent.json")
    step(EX + "/analyze.py", work/"exchange")
    step(EX + "/verify.py", work/"exchange")
    check(EX, "exchange", "contrasts.csv.xz galectin_reference.csv inputs.json reference_floor.csv summary.csv")
    step(MG + "/archive.py", "unpack", work/"anchor_inputs")
    step(MG + "/evaluate.py", work/"anchor_inputs", work/"anchor_results")
    check(MG, "anchor_results", "cells.csv endpoints.csv paired.csv proposals.csv.gz receipt_hashes.csv summary.csv")
    step(RB + "/study.py", BENCH/"retinol_response", work/"water")
    step(RB + "/verify.py", BENCH/"retinol_response", work/"water")
    check(RB, "water", "couplings.csv poses.csv dominance.csv layers.csv rankings.csv.gz solute_water.csv.gz")
    independent = json.loads((work/"water/independent.json").read_text())
    assert independent["all_mask_ranks_identical"] and independent["all_20_layer_ranks_identical"]
    assert independent["whole_system_E"] == 282 and min(independent["strict_lower_margin_kJ_mol"].values()) > 0
    results["water_check"] = independent
    results["complete"] = True
    record()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("fresh_directory", type=Path)
    p.add_argument("receipt", type=Path)
    opts = p.parse_args()
    run(opts.fresh_directory.resolve(), opts.receipt.resolve())
