"""Check legacy, mixed and normal single-ligand CLI dispatch on a frozen reciprocal cell."""
import argparse
import hashlib
import json
import shutil
from pathlib import Path
import sys
import tarfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "rebaseline_search"))
from fixed import panel

OPTIONS = {
    "ordinary": ([], 3),
    "separate": (["--separate_hunt_chain"], 0),
    "mixed_rotation": (["--rigid_reorientation", "mixed"], 0),
    "centered_rotation": (["--rigid_reorientation", "centered"], 0),
    "balanced": (["--balanced_torsion_search"], 0),
    "prepared": (["--prepared_torsion_starts"], 2),
    "pocket": (["--pocket_start_radius", "2.0"], 2),
}


def audit(records, files):
    for key, (opts, expected) in OPTIONS.items():
        for role in ("stable", "candidate", "spread"):
            name = key + "-" + role
            row = records[name]
            assert row["status"] == "ok" and row["binary_sha256"]
            for ext in (".pdbqt", ".log"):
                assert hashlib.sha256(files(name + ext)).hexdigest() == row[ext]
        def value(role, field):
            return records[key + "-" + role][field]
        assert value("candidate", ".pdbqt") == value("spread", ".pdbqt")
        if expected == 0:
            assert value("candidate", ".pdbqt") == value("stable", ".pdbqt")
        log = files(key + "-spread.log").decode()
        assert log.count("Population spread: proposals=8 ") == expected
        if expected == 2:
            def worker(role):
                lines = files(key + "-" + role + ".log").decode().splitlines()
                return [l for l in lines if l.startswith(("Search trajectory: index=2 ", "Hunt chain: index=2 "))]
            assert len(worker("stable")) == 2 and worker("stable") == worker("candidate")


def run(work, out, stable, candidate, spread):
    raw = work / "raw"
    raw.mkdir(parents=True, exist_ok=False)
    out.mkdir(parents=True, exist_ok=False)
    refs = [c for c in panel.panel(work / "fixtures") if c[0] == "reciprocal"
            and c[2]["pdb"] == "4GHI" and c[3]["pdb"] == "5TBM" and c[-2] == 85231]
    (case,) = refs
    records = {}
    execute = panel.execute
    for key, (opts, _) in OPTIONS.items():
        for role, binary in (("stable", stable), ("candidate", candidate), ("spread", spread)):
            label = key + "-" + role
            staging = work / label
            staging.mkdir()
            def save(argv, log, timeout):
                cmd = argv + opts
                res = execute(cmd, log, timeout)
                records[label] = dict(**res, binary_sha256=panel.digest(binary), argv=cmd)
                return res
            panel.execute = save
            try:
                row, _ = panel.dock(("candidate", binary, staging, case))
                assert row["status"] == "ok"
                for ext in (".pdbqt", ".log"):
                    dest = raw / (label + ext)
                    shutil.copyfile(staging / (row["key"] + ext), dest)
                    records[label][ext] = panel.digest(dest)
            finally:
                panel.execute = execute
    audit(records, lambda n: (raw / n).read_bytes())
    (out / "records.json").write_text(json.dumps(records, indent=2) + "\n")
    with tarfile.open(out / "raw.tar.xz", "w:xz") as tar:
        for f in sorted(raw.iterdir()):
            tar.add(f, arcname=f.name)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    sp = p.add_subparsers(dest="mode", required=True)
    r = sp.add_parser("run")
    for name in ("work", "out", "stable", "candidate", "spread"):
        r.add_argument(name, type=lambda v: Path(v).resolve())
    sp.add_parser("check")
    kw = vars(p.parse_args())
    if kw.pop("mode") == "run":
        run(**kw)
    else:
        out = HERE / "routing"
        with tarfile.open(out / "raw.tar.xz") as tar:
            audit(json.loads((out / "records.json").read_text()), lambda n: tar.extractfile(n).read())
        print("Verified CLI fallback, mixed and ordinary dispatch against native pools.")
