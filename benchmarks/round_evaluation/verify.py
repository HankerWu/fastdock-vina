"""Verify archived coordinates, raw affinity outputs, resource gates, and the frozen cross-ranking."""

import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
CHECKS = (
    ("native.py", "check"),
    ("disclosed.py", "verify"),
    ("summarize.py",),
    ("affinity.py", "verify"),
    ("resource_match.py", "verify"),
    ("upstream_counts.py", "check"),
    ("keap1_rerank.py",),
)


if __name__ == "__main__":
    for name, *args in CHECKS:
        subprocess.run(
            [sys.executable, str(HERE / name), *args],
            cwd=HERE.parents[1],
            check=True,
            env=dict(
                os.environ,
                OPENBLAS_NUM_THREADS="1",
                OMP_NUM_THREADS="1",
                OPENMM_CPU_THREADS="1",
            ),
        )
    print(
        "Verified historical regressions, fixed assays, six-source resource gates, native defaults and KEAP1 cross-ranking."
    )
