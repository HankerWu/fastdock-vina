"""Recheck the registered outcomes from the archived source objects, coordinates and clocks."""

import json
import os
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BENCH = ROOT / "benchmarks"


def main():
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OPENMM_CPU_THREADS="1")

    def check(name, *args):
        subprocess.run(
            [sys.executable, BENCH / name, *args], cwd=ROOT, check=True, env=env
        )

    h = "optimizer_transition_audit/"
    c = "rebaseline_search/"
    v = "rebaseline_validation/"
    for name in (
        "stage_local_hunt/verify_round.py",
        "fork_round/verify.py",
        "gate_round/verify.py",
    ):
        check(name)
    check(h + "verify.py")
    check(h + "factor.py")
    check(h + "factor.py", BENCH / h / "new_seeds", "--new-seeds")
    check(h + "source_controls.py", "verify", BENCH / h / "source_controls")
    check(c + "analysis.py")
    check(c + "trajectories.py", "analyze", BENCH / c / "trajectories")
    check(c + "seeds.py", "analyze")
    check(c + "disclosed.py", "summarize")
    check("score_transfer_audit/verify.py")
    check(v + "cost.py", "check", HERE / "cost")
    check(v + "expand_cost.py", "check", HERE / "expanded_cost")
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        with tarfile.open(HERE / "external/inputs.tar.xz") as arc:
            arc.extractall(work, filter="data")
        for t in ("BCL2L1", "NUDT1", "DPP4"):
            check(v + "external_panel.py", t, work / t, "check", HERE / "external" / t)
        # Verify the exact experimental commit in isolation even when GitHub has
        # assigned a different commit ID to the same experimental source tree.
        clone = work / "source"
        subprocess.run(
            ["git", "clone", "--quiet", "--shared", "--no-checkout", ROOT, clone],
            check=True,
        )
        built = json.loads((HERE / "builds.json").read_text())["versions"]["candidate"]
        subprocess.run(
            [
                "git",
                "-C",
                clone,
                "fetch",
                "--quiet",
                BENCH / c / "candidate.bundle",
                built["revision"],
            ],
            check=True,
        )
        tree = subprocess.check_output(
            ["git", "-C", clone, "rev-parse", built["revision"] + ":src"], text=True
        ).strip()
        assert tree == built["src_tree"]
    check(v + "profile/run.py", "check", HERE / "profile/results")
    check(v + "register.py")
    check("cumulative/ledger.py")
    print(
        "Verified historical optimizer interventions, four-source search, fixed-coordinate scores, external deposits, runtime matching and ledger."
    )


if __name__ == "__main__":
    main()
