"""Recalculate every new same-assay, resource and passive-counter result from archived native outputs."""

import json
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
BINARY = json.loads(
    (HERE.parent / "search_reconstruction_round/candidate-build.json").read_text()
)["binary_sha256"]
COMMANDS = (
    ("assay_round.py", "verify", BINARY),
    ("keap1_assay.py", "check"),
    ("keap1_counts.py",),
    ("keap1_primary.py",),
    ("time_panel.py", "check"),
    ("confirm.py",),
    ("cost_counts.py",),
    ("cost_counts.py", "--panel", "confirmation"),
)

if __name__ == "__main__":
    for name, *args in COMMANDS:
        subprocess.run(
            [sys.executable, HERE / name, *args],
            env=dict(os.environ, OPENBLAS_NUM_THREADS="1"),
            check=True,
        )
    print(
        "Verified all four-source affinity panels, held-out SPR and both timing confirmations."
    )
