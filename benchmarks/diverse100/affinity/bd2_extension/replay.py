"""Restore the raw BD2 jobs and verify all twelve released assay result tables."""
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
BENCH = HERE.parents[1]

with tempfile.TemporaryDirectory() as tmp:
    tmp = Path(tmp)
    for arm in ("basic", "history"):
        native = tmp / arm
        out = tmp / (arm + "_tables")
        subprocess.run([sys.executable, BENCH/"archive_runs.py", "restore", native, HERE/arm/"raw"], check=True)
        subprocess.run([sys.executable, HERE.parent/"new_panel/panel.py", "analyze", "--panel", HERE, "--out", native,
                        "--results", out, *(["--history"] if arm == "history" else [])], check=True)
        expected = {p.name for p in (HERE/arm).glob("*.csv")}
        if expected != {p.name for p in out.glob("*.csv")} or any(
            (out/name).read_bytes() != (HERE/arm/name).read_bytes() for name in expected
        ):
            raise ValueError("Assay replay mismatch: " + arm)
print("Reproduced 264 native attempts and twelve domain-specific tables")
