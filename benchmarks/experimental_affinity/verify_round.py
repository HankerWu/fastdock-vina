"""Verify the frozen cohort, native statistics, holdouts, linkage and cumulative rows."""
import hashlib
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def main():
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", OPENBLAS_NUM_THREADS="1")
    manifest = HERE/"MANIFEST.sha256"
    declared = {}
    for line in manifest.read_text().splitlines():
        digest, name = line.split("  ", 1)
        if name in declared or hashlib.sha256((HERE/name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Duplicate or changed round artifact: {name}")
        declared[name] = digest
    tracked = subprocess.check_output(["git", "ls-files", "-z", "--", "."], cwd=HERE)
    expected = {p.decode() for p in tracked.split(b"\0") if p} - {manifest.name}
    if set(declared) != expected:
        raise ValueError(f"Manifest membership differs from this commit: {expected ^ set(declared)}")
    scripts = [HERE/"verify_cohort.py", HERE/"native/verify.py",
               HERE/"holdouts/verify.py", HERE/"pilot/verify.py", ROOT/"benchmarks/cumulative/ledger.py"]
    for script in scripts:
        subprocess.run([sys.executable,script],cwd=ROOT,env=env,check=True)
    with tempfile.TemporaryDirectory() as folder:
        out=Path(folder)/"linkage.json"
        subprocess.run([sys.executable,HERE/"history/linkage.py",out],cwd=ROOT,env=env,check=True)
        if out.read_bytes() != (HERE/"history/linkage.json").read_bytes():
            raise ValueError("FOLR1 response differs from archive")
    receipt=json.loads((HERE/"history/replay_receipt.json").read_text())
    for name,digest in receipt["byte_identical"].items():
        if hashlib.sha256((ROOT/name).read_bytes()).hexdigest()!=digest:
            raise ValueError(f"Historical reference changed: {name}")
    print(f"Verified linkage and {len(receipt['byte_identical'])} historical reference outputs.")


if __name__=="__main__":
    main()
