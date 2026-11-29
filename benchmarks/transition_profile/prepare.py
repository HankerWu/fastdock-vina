"""Rerun upstream chemical preparation from the frozen depositions and check every input."""

import argparse
import hashlib
from importlib.metadata import version
import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import time

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
HUMAN = BENCH / "cubic_grid/human_panel"
MANIFEST = BENCH / "geometry_comparison/upstream/four_versions/inputs.json"


def one(directory, pdb):
    sys.path.insert(0, str(HUMAN))
    import panel

    sys.path.insert(0, str(BENCH / "paired_crossdocking"))
    import run as chemistry

    (entry,) = [
        (t, p, l) for t, ds in panel.PANELS.items() for p, l in ds.items() if p == pdb
    ]
    panel.prepare_entry(entry, directory, chemistry)


def run(work, out):
    work.mkdir(parents=True, exist_ok=False)
    out.mkdir(parents=True, exist_ok=True)
    with tarfile.open(HUMAN / "depositions.tar.xz") as a:
        a.extractall(work, filter="data")
    original = json.loads(MANIFEST.read_text())["inputs"]
    records = []
    for pdb in sorted(
        ("4GHI", "5TBM", "1FKG", "1FKH", "1RBP", "3FMZ", "2NNQ", "3FR2", "3ANR", "7AKL")
    ):
        log = work / (pdb + ".log")
        clock = time.perf_counter()
        with log.open("wb") as f:
            proc = subprocess.Popen(
                [sys.executable, __file__, str(work), str(out), "--one", pdb],
                stdout=f,
                stderr=subprocess.STDOUT,
            )
            _, status, u = os.wait4(proc.pid, 0)
            proc.returncode = os.waitstatus_to_exitcode(status)
        record = dict(
            pdb=pdb,
            exit=proc.returncode,
            wall_s=time.perf_counter() - clock,
            cpu_s=u.ru_stime + u.ru_utime,
            peak_rss_kib=u.ru_maxrss,
        )
        path = work / pdb / "preparation.json"
        meta = json.loads(path.read_text()) if path.exists() else {}
        record["status"] = meta.get("status", "failed")
        record["error"] = meta.get("error")
        for name in ("ligand.pdbqt", "receptor.pdbqt"):
            path = work / pdb / name
            got = (
                hashlib.sha256(path.read_bytes()).hexdigest() if path.exists() else None
            )
            record[name] = dict(
                output=got,
                frozen=original[pdb][name],
                same=(got == original[pdb][name]),
            )
        records.append(record)
    (out / "chemistry.json").write_text(
        json.dumps(
            dict(
                env={
                    k: version(k)
                    for k in ("rdkit", "meeko", "gemmi", "openmm", "pdbfixer")
                },
                records=records,
            ),
            indent=2,
        )
        + "\n"
    )
    with tarfile.open(out / "chemistry.tar.xz", "w:xz") as a:
        for p in sorted(work.rglob("*")):
            if p.is_file() and "raw" not in p.relative_to(work).parts:
                a.add(p, arcname=str(p.relative_to(work)))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--one")
    a = p.parse_args()
    if a.one:
        one(a.work, a.one)
    else:
        run(a.work.resolve(), a.out.resolve())
