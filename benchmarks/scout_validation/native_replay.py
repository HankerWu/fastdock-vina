"""Re-run four independently built ELF files with actual default search settings in a clean checkout."""
import argparse
import csv
import hashlib
import json
import subprocess
import sys
import tarfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BENCH = HERE.parent
sys.path.insert(0, str(BENCH / "geometry_comparison/upstream/four_versions"))
import run_panel

STAGES = ("hunt_evals", "second_evals", "explicit_evals")


def git(*args):
    return subprocess.check_output(["git", "-C", ROOT, *args], text=True).strip()


def check(work, binaries, expected):
    assert git("rev-parse", "HEAD") == expected
    assert not git("status", "--porcelain")
    assert not work.is_relative_to(ROOT)
    work.mkdir(parents=True, exist_ok=False)
    fixture = next(c for c in run_panel.panel(work / "inputs") if c[0] == "default" and c[2]["pdb"] == "3ANR")
    receipts = {}
    for role, binary in zip(("official", "parent", "stable", "candidate"), binaries, strict=True):
        scout = role == "candidate"
        record = json.loads((HERE / "builds" / ("scout.json" if scout else f"{role}.json")).read_text())
        assert git("rev-parse", record["revision"] + ":src") == record["src_tree"]
        assert binary.read_bytes().startswith(b"\x7fELF") and run_panel.digest(binary) == record["binary_sha256"]
        authority = json.loads((BENCH / "round_evaluation/native/identity.json").read_text())["stable" if scout else role]
        for flag in ("--help", "--help_advanced"):
            assert hashlib.sha256(subprocess.check_output([binary, flag])).hexdigest() == authority[flag]
        assert subprocess.check_output([binary, "--version"], text=True).strip() == record["version"]
        archive = (BENCH / "persistent_scout/scout/fixed") if scout else (BENCH / "round_evaluation/native")
        with (archive / "cells.csv").open() as stream:
            ref, = (r for r in csv.DictReader(stream) if r["cohort"] == "default" and r["query"] == "3ANR" and r["arm"] == role)
        r, modes = run_panel.dock((role, binary, work, fixture))
        with tarfile.open(archive / "raw.tar.xz") as tar:
            native = tar.extractfile(ref["key"] + ".pdbqt").read()
        assert (work / (r["key"] + ".pdbqt")).read_bytes() == native
        assert r["status"] == "ok" and r["pool_sha256"] == ref["pool_sha256"] and r["modes"] == int(ref["modes"])
        assert abs(r["first"] - float(ref["first"])) < 1e-9
        if role in ("stable", "candidate"):
            assert all(r[k] == int(ref[k]) for k in STAGES)
        receipts[role] = {"source": record["revision"], "tree": record["src_tree"], "binary": record["binary_sha256"],
                          "pool": r["pool_sha256"], "modes": len(modes), "top1_A": r["first"], "oracle_A":r["best"],
                          "native_counts": {k: r[k] for k in STAGES}, "cpu_s":r["cpu_s"], "wall_s":r["wall_s"], "peak_rss_kib":r["peak_rss_kib"]}
    assert not git("status", "--porcelain")
    certificate = {"checkout": expected, "production_src": git("rev-parse", "HEAD:src"), "native_default": "3ANR->7AKL 85231", "roles": receipts}
    (work / "certificate.json").write_text(json.dumps(certificate, indent=2) + "\n")
    print(json.dumps(certificate, indent=2))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("expected")
    p.add_argument("work", type=lambda v: Path(v).resolve())
    p.add_argument("binaries", nargs=4, type=lambda v: Path(v).resolve())
    a = p.parse_args()
    check(a.work, a.binaries, a.expected)
