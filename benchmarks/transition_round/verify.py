"""Verify identities, archived native evidence and every result table in this round."""

import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
ROOT = BENCH.parent


def main():
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OPENMM_CPU_THREADS="1")

    def check(path, *args):
        subprocess.run(
            [sys.executable, BENCH / path, *args], cwd=ROOT, check=True, env=env
        )

    versions = json.loads((HERE / "builds.json").read_text())["versions"]
    current = subprocess.check_output(
        ["git", "rev-parse", "HEAD:src"], cwd=ROOT, text=True
    ).strip()
    assert (
        current == versions["stable"]["src_tree"]
    ), "research-only snapshot expects the entry production src tree"
    for role in ("parent", "stable", "candidate"):
        r = versions[role]
        got = subprocess.check_output(
            ["git", "rev-parse", r["revision"] + ":src"], cwd=ROOT, text=True
        ).strip()
        assert r["src_tree"] == got
    pre = versions["preimage"]
    got = subprocess.check_output(
        ["git", "rev-parse", pre["published_source_commit"] + ":src"],
        cwd=ROOT,
        text=True,
    ).strip()
    assert got == pre["src_tree"]
    with tempfile.TemporaryDirectory() as temp:
        # The official project is not an ancestor of the fork's imported history.
        check("cumulative/source/verify.py")
        check("exhaustion_transition/audit.py")
        check("exhaustion_transition/check_energies.py")
        check("receptor_pair_audit/check.py")
        check("transition_validation/verify.py")
        check("transition_profile/profile.py", "check")
        check("transition_profile/check_chemistry.py")
        for name in ("assay_panel", "affinity_counters", "register", "scaffolds"):
            check("transition_round/" + name + ".py")
        check("transition_round/disclosed_panel.py", "check")
        d = Path(temp) / "disclosed"
        check(
            "transition_round/disclosed_panel.py",
            "summarize",
            BENCH / "transition_validation/fixed/cells.csv",
            d,
        )
        for p in d.iterdir():
            assert (
                HERE / "disclosed/summary" / p.name
            ).read_bytes() == p.read_bytes(), p.name
    check("cumulative/ledger.py")
    print(
        "Verified research-only source identity, native traces, paired receptor interventions, coordinates, assays, costs and deployment ledger."
    )


if __name__ == "__main__":
    main()
