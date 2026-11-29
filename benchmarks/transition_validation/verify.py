"""Check archive digests, independently reconstructed coordinates, CPU matching and comparisons."""
import json
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile

from analyze import FOUR, HERE, HISTORY, BENCH
from evaluate import verify


def main():
    checks = [(HERE/"fixed", 65), (HERE/"seeds", 80), (HISTORY/"preimage", 65),
              (FOUR/"results", 260), (FOUR/"default_completion", 1), (BENCH/"gate_cost/fixed", 65)]
    checks.extend((HISTORY/"seeds"/role, 80) for role in ("official", "parent", "stable", "candidate"))
    for folder, n in checks:
        result = verify(folder, n)
        if (folder/"verification.json").exists():
            assert result == json.loads((folder/"verification.json").read_text())
    locked = json.loads((BENCH/"rebaseline_validation"/"builds.json").read_text())["versions"]
    costs = json.loads((HERE/"cost/context.json").read_text())["binary_sha256"]
    assert costs["candidate"] == (HERE/"fixed/binary.sha256").read_text().strip()
    assert costs["candidate"] == (HERE/"seeds/binary.sha256").read_text().strip()
    for arm in ("official", "parent", "stable"):
        assert costs[arm] == locked[arm]["binary_sha256"]
    for family in ("ADRB2","XIAP"):
        assert costs == json.loads((HERE/"external"/family/"binaries.json").read_text())
    def run(*args):
        return subprocess.check_output([sys.executable,*args],text=True)
    with tempfile.TemporaryDirectory() as tmp:
        inputs = Path(tmp)
        with tarfile.open(HERE/"external/inputs.tar.xz") as arc:
            arc.extractall(inputs, filter="data")
        for family in ("ADRB2","XIAP"):
            folder=HERE/"external"/family
            result = json.loads(run(HERE/"holdout.py",family,inputs/family,"check",folder))
            assert result == json.loads((folder/"verification.json").read_text())
    run(HERE/"cost.py","check",HERE/"cost")
    run(HERE/"analyze.py")
    run(HERE/"counters/replay.py", "check", HERE/"counters")
    print("Fixed 65, disclosed 80, prospective 80, timed 132, 338 native counter replays and source hashes verified.")


if __name__ == "__main__":
    main()
