"""Repeat a complete EPAS1 wet receiver library and both native first-pose paths."""

import argparse
import json
from pathlib import Path
import tarfile
import tempfile

from experiment import HERE, timed


def replay(work, probe, official):
    case = work / "5TBM-4GHI"
    rec = case / "wet.pdbqt"
    side = case / "parts_flex.pdbqt"
    center = json.loads((work / "fixtures/4GHI/preparation.json").read_text())["center"]
    ids = (case / "ids.txt").read_text().split()
    with tempfile.TemporaryDirectory() as tmp:
        dest = Path(tmp)
        cmd = [probe, rec, side, *center, case / "input", dest, 40, case / "ids.txt"]
        timed(cmd, dest, "batch")
        assert (dest / "batch.log").read_bytes() == (
            case / "wet/batch.log"
        ).read_bytes()
        for uid in ids:
            assert (dest / (uid + ".pdbqt")).read_bytes() == (
                case / "wet" / (uid + ".pdbqt")
            ).read_bytes()
        cmd = [
            official,
            "--receptor",
            rec,
            "--flex",
            side,
            "--ligand",
            case / "input" / (ids[0] + ".pdbqt"),
            "--cpu",
            "1",
            "--seed",
            "59741",
            "--local_only",
            "--out",
            dest / "bare.pdbqt",
            "--spacing",
            ".375",
        ]
        for axis, c in zip("xyz", center):
            cmd += ["--center_" + axis, str(c), "--size_" + axis, "32"]
        timed(cmd, dest, "bare")
        assert (dest / "bare.pdbqt").read_bytes() == (
            case / "wet/cli/bare.pdbqt"
        ).read_bytes()
        return {
            k: json.loads((dest / (k + ".json")).read_text()) for k in ("batch", "bare")
        }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("probe", "official", "receipt"):
        p.add_argument(name, type=Path)
    a = p.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        with tarfile.open(HERE / "raw.tar.xz") as f:
            f.extractall(tmp, filter="data")
        receipt = replay(Path(tmp), a.probe.resolve(), a.official.resolve())
        a.receipt.write_text(json.dumps(receipt, indent=2) + "\n")
