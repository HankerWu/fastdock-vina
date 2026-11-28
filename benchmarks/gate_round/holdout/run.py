"""Evaluate the two fixed HSP90AA1 structures through the longitudinal CLI."""
import argparse
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "stage_local_structure"))
import external

CASES = [("1UY7", "PU4"), ("1UYF", "PU1")]


def structures(fixtures):
    rows = json.loads((fixtures / "manifest.json").read_text())
    assert [(r["pdb"], r["ligand"]) for r in rows] == CASES
    cases, excluded = [], []
    for row in rows:
        folder = fixtures / row["pdb"]
        for file, digest in row["sha256"].items():
            assert external.run_panel.digest(folder / file) == digest
        if row["status"] != "ready":
            excluded.append(dict(query=row["pdb"], reason=row["reason"]))
            continue
        info = json.loads((folder / "metadata.json").read_text())
        lines = (folder / (row["pdb"] + ".pdb")).read_text().splitlines()
        assert info["chain"] == "A" and info["target"] == "HSP90AA1"
        refs = [l for l in lines if l.startswith("DBREF ") and l[12] == "A" and l[33:39] == "P07900"]
        assert len(refs) == 1
        line = refs[0]
        assert int(line[14:18]) - int(line[55:60]) == int(line[20:24]) - int(line[62:67]) == 1
        ca = {}
        for atom in lines:
            if (atom.startswith("ATOM  ") and atom[21] == "A" and atom[16] in " A"
                    and atom[12:16].strip() == "CA"):
                key = atom[22:27].strip() + ":" + atom[17:20]
                assert key not in ca
                ca[key] = [float(atom[i:i+8]) for i in (30, 38, 46)]
        cases.append(dict(info, ca=ca))
    return cases, excluded


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("fixtures", type=Path)
    p.add_argument("work", type=Path)
    cmd = p.add_subparsers(dest="action", required=True)
    run = cmd.add_parser("run")
    run.add_argument("arm", choices=external.run_panel.ARMS)
    run.add_argument("binary", type=Path)
    collect = cmd.add_parser("collect")
    collect.add_argument("output", type=Path)
    opt = p.parse_args()
    external.structures = structures
    if opt.action == "run":
        external.run(opt.fixtures, opt.work, opt.arm, opt.binary)
    else:
        external.collect(opt.fixtures, opt.work, opt.output)
