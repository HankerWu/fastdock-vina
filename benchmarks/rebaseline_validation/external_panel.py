"""Run frozen target pairs through the existing docking and independent RMSD entries."""

import argparse
import hashlib
import json
import resource
import sys
from pathlib import Path

BENCH = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BENCH / "stage_local_structure"))

PAIRS = {
    "BCL2L1": [("4QVX", "3CQ"), ("3ZLR", "X0B")],
    "NUDT1": [("4N1T", "2GD"), ("4N1U", "2GE")],
    "DPP4": [("1X70", "715"), ("2ONC", "SY1")],
}
ACCESSIONS = {"BCL2L1": "Q07817", "NUDT1": "P36639", "DPP4": "P27487"}
SEEDS = (85231, 85237, 90101, 90103, 90107, 90109, 90113, 90119)


def structures(fixtures, *, uniprot_numbering=False):
    rows = json.loads((fixtures / "manifest.json").read_text())
    target = rows[0]["target"]
    assert [(r["pdb"], r["ligand"]) for r in rows] == PAIRS[target]
    cases, exclusions = [], []
    paired = sum(r["status"] == "ready" for r in rows) > 1
    for row in rows:
        folder = fixtures / row["pdb"]
        assert row["target"] == target
        for file, digest in row["sha256"].items():
            assert hashlib.sha256((folder / file).read_bytes()).hexdigest() == digest
        if row["status"] != "ready":
            exclusions.append(dict(query=row["pdb"], reason=row["reason"]))
            continue
        info = json.loads((folder / "metadata.json").read_text())
        lines = (folder / (row["pdb"] + ".pdb")).read_text().splitlines()
        chain = info["chain"]
        segs = [
            l
            for l in lines
            if l.startswith("DBREF ")
            and l[12] == chain
            and l[33:39].strip() == ACCESSIONS[target]
        ]
        offsets = {
            (int(l[14:18]) - int(l[55:60]), int(l[20:24]) - int(l[62:67])) for l in segs
        }
        if not segs or (
            paired
            and (len(offsets) != 1 or next(iter(offsets))[0] != next(iter(offsets))[1])
        ):
            raise ValueError(
                f"Ambiguous reference numbering for {row['pdb']}: {offsets}"
            )
        info["offset"] = next(iter(offsets))[0] if paired else None
        ca = {}
        for l in lines:
            if (
                l.startswith("ATOM  ")
                and l[21] == chain
                and l[16] in " A"
                and l[12:16].strip() == "CA"
            ):
                residue = l[22:27].strip()
                if uniprot_numbering and paired:
                    residue = str(int(l[22:26]) - info["offset"]) + l[26].strip()
                key = residue + ":" + l[17:20]
                assert key not in ca
                ca[key] = [float(l[i : i + 8]) for i in (30, 38, 46)]
        cases.append(dict(info, ca=ca))
    if not uniprot_numbering:
        assert len({c["offset"] for c in cases}) <= 1
    return cases, exclusions


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("target", choices=PAIRS)
    p.add_argument("fixtures", type=Path)
    sub = p.add_subparsers(dest="stage", required=True)
    sub.add_parser("prepare")
    run = sub.add_parser("run")
    run.add_argument("work", type=Path)
    run.add_argument("arm", choices=("official", "parent", "stable", "candidate"))
    run.add_argument("binary", type=Path)
    collect = sub.add_parser("collect")
    collect.add_argument("work", type=Path)
    collect.add_argument("out", type=Path)
    check = sub.add_parser("check")
    check.add_argument("out", type=Path)
    o = p.parse_args()
    if o.stage == "prepare":
        sys.path.insert(0, str(BENCH / "cumulative/external"))
        import prepare

        prepare.CASES = [(pdb, ligand, o.target) for pdb, ligand in PAIRS[o.target]]
        sys.argv = [sys.argv[0], str(o.fixtures)]
        prepare.main()
        peak = max(
            resource.getrusage(kind).ru_maxrss
            for kind in (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN)
        )
        (o.fixtures / "preparation_peak_kib.txt").write_text(str(peak) + "\n")
        return
    import external

    external.structures = structures
    external.run_panel.replay.SEEDS = SEEDS
    if o.stage == "run":
        external.run(o.fixtures, o.work, o.arm, o.binary)
    elif o.stage == "collect":
        external.collect(o.fixtures, o.work, o.out)
    else:
        print(json.dumps(external.verify(o.fixtures, o.out), indent=2))


if __name__ == "__main__":
    main()
