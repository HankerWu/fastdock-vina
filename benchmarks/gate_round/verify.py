"""Recalculate this round from the archived traces, deposited structures and CLI outputs."""
import csv
import json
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
    subprocess.run([sys.executable, BENCH/script, *args], cwd=ROOT,
                   env={**os.environ, "OPENBLAS_NUM_THREADS":"1"}, check=True)


def holdout(work):
    sys.path.insert(0, str(BENCH/"stage_local_structure"))
    import external
    h = HERE/"holdout"
    with tarfile.open(h/"inputs.tar.xz") as arc:
        arc.extractall(work, filter="data")
    for name in ("results", "repeat-results"):
        folder = h/name
        verify = external.verify(work, folder)
        assert verify == json.loads((folder/"verification.json").read_text())
        assert verify["cells"] == 32 and verify["published_poses"] == 288
        binaries = json.loads((folder/"binaries.json").read_text())
        registered = json.loads((BENCH/"fork_structure/builds.json").read_text())["versions"]
        assert binaries == {arm:r["binary_sha256"] for arm,r in registered.items()}
        rows = list(csv.DictReader((folder/"cells.csv").read_text().splitlines()))
        pairs = {(r["arm"],r["query"],r["receiver"],r["seed"]):r["pool_sha256"] for r in rows}
        assert len(pairs) == len(rows)
        if name == "results":
            original = pairs
        else:
            assert pairs == original
    print("HSP90AA1 deposited references and two runs of 32 pools / 288 modes verified.")


def main():
    run("gate_intervention/verify.py")
    run("gate_forward/reverse_audit.py")
    run("gate_intervention/tail_screen.py", BENCH/"gate_intervention/screen")
    run("gate_forward/run.py")
    run("gate_cost/fixed.py", "verify", BENCH/"gate_cost/fixed")
    run("gate_cost/timing.py", "verify", BENCH/"gate_cost/references")
    run("gate_cost/bridge/bridge.py", "verify", BENCH/"gate_cost/bridge/results")
    run("gate_round/pooled.py")
    run("gate_round/affinity.py")
    with tempfile.TemporaryDirectory() as temp:
        holdout(Path(temp))
    run("cumulative/ledger.py")
    src = "eda07a749c7ddee37142e57976ff8fa509860d0c"
    assert subprocess.check_output(["git", "rev-parse", "1c672a8:src"], cwd=ROOT, text=True).strip() == src
    print("Verified causal interventions, native controls, cost exclusions, fixed assays, HSP90AA1 and the ledger.")


if __name__ == "__main__":
    main()
