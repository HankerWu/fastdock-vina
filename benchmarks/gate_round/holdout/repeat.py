"""Rebuild both inputs from deposits and compare a new four-source execution with the first."""
import argparse
import json
import hashlib
import re
import shutil
import sys
import resource
import subprocess
import tarfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "geometry_metric"))
import panel

CASES = [("1UY7", "PU4"), ("1UYF", "PU1")]


def main(work, binaries, out):
    work.mkdir(parents=True, exist_ok=False)
    orig, prep = work / "original", work / "prepared"
    with tarfile.open(HERE / "inputs.tar.xz") as arc:
        arc.extractall(orig, filter="data")
    rows = json.loads((orig / "manifest.json").read_text())
    cost = []
    for (pdb, ligand), row in zip(CASES, rows, strict=True):
        dest = prep / pdb
        dest.mkdir(parents=True)
        for file in (pdb + ".pdb", ligand + ".cif"):
            shutil.copy(orig / pdb / file, dest / file)
        t = time.monotonic()
        start = resource.getrusage(resource.RUSAGE_CHILDREN)
        s = time.process_time()
        panel.prepare(prep, pdb, ligand, "HSP90AA1")
        u = resource.getrusage(resource.RUSAGE_CHILDREN)
        cost.append(dict(pdb=pdb, wall_s=time.monotonic()-t,
                         cpu_s=time.process_time()-s+u.ru_utime+u.ru_stime-start.ru_utime-start.ru_stime))
        for file, digest in row["sha256"].items():
            expected = (orig/pdb/file).read_bytes()
            actual = (dest/file).read_bytes()
            assert hashlib.sha256(expected).hexdigest() == digest
            if file == "prep.log":
                # Meeko reports the absolute destination of its receptor output.
                pattern = rb"(?m)^/[^\n]+/receptor\.pdbqt(?= <-- static)"
                assert re.sub(pattern, b"receptor.pdbqt", actual) == re.sub(pattern, b"receptor.pdbqt", expected)
            elif file == "chain-A.pdb":
                # OpenMM writes the run date in its header. Compare all coordinate lines.
                pattern = rb"(?m)^(REMARK   1 CREATED WITH OPENMM [^,]+, )\d{4}-\d{2}-\d{2}$"
                assert re.sub(pattern, rb"\1DATE", actual) == re.sub(pattern, rb"\1DATE", expected)
            else:
                assert actual == expected, (pdb, file)
            row["sha256"][file] = hashlib.sha256(actual).hexdigest()
    (prep/"manifest.json").write_text(json.dumps(rows, indent=2)+"\n")
    builds = dict(candidate="stable", stable="predecessor", parent="parent", official="official")
    for arm, role in builds.items():
        subprocess.run([sys.executable, HERE/"run.py", prep, work/"run", "run", arm,
                        binaries/role/"vina"], check=True)
    subprocess.run([sys.executable, HERE/"run.py", prep, work/"run", "collect", out], check=True)
    import csv
    def cells(directory):
        with (directory/"cells.csv").open() as f:
            return {r["key"]:r for r in csv.DictReader(f)}
    before, after = cells(HERE/"results"), cells(out)
    assert before.keys() == after.keys() and len(after) == 32
    mutable = ("cpu_s","user_s","system_s","wall_s","peak_rss_kib")
    for key in before:
        for k in before[key]:
            if k not in mutable:
                assert before[key][k] == after[key][k], (key,k)
    (out/"repeat.json").write_text(json.dumps(dict(preparation=cost, identical_cells=len(before),
       unchanged_modes=sum(int(r["modes"]) for r in after.values())), indent=2)+"\n")


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("work","binaries","out"):
        p.add_argument(key,type=lambda v:Path(v).resolve())
    main(**vars(p.parse_args()))
