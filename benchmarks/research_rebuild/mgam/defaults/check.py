"""Independent standard-library evaluation of all archived stock outputs and paired changes."""

import argparse
import csv
import hashlib
import json
import math
import tarfile
from pathlib import Path


def cells(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def check(old, fresh, rpt):
    stored = {
        (r["regime"], r["task_id"], r["engine"]): r for r in cells(rpt / "cells.csv")
    }
    stage = [(r["task_id"], r["engine"]) for r in cells(rpt / "paired.csv")]
    verified = {}
    residuals = []
    with tarfile.open(old) as before, tarfile.open(fresh) as after:

        def read(f, p):
            return f.extractfile(p).read()

        for regime, f in (("native", after), ("nominal", before)):
            for case, arm in stage:
                ident = f"raw/{regime}.{case}.{arm}.410017"
                record = json.loads(read(f, ident + ".json"))
                baseline = stored[regime, case, arm]
                assert record["status"] == baseline["status"]
                if record["status"] != "ok":
                    continue
                pose = read(f, ident + ".pdbqt")
                assert hashlib.sha256(pose).hexdigest() == record["pose_sha256"]
                ref = json.loads(read(before, "inputs/" + record["task"]["reference"]))
                rms = []
                for block in pose.decode().split("ENDMDL")[:-1]:
                    xyz = {
                        int(l[6:11]): tuple(float(l[i : i + 8]) for i in (30, 38, 46))
                        for l in block.splitlines()
                        if l[:6].strip() in ("ATOM", "HETATM")
                    }
                    d = [
                        math.sqrt(
                            sum(
                                math.dist(xyz[i], p) ** 2
                                for i, p in zip(ref["serials"], coords, strict=True)
                            )
                            / len(coords)
                        )
                        for coords in ref["references"]
                    ]
                    rms.append(min(d))
                vals = dict(
                    top1_A=rms[0],
                    best3_A=min(rms[:3]),
                    best5_A=min(rms[:5]),
                    oracle_A=min(rms),
                    regret_A=rms[0] - min(rms),
                )
                for name, x in vals.items():
                    residuals.append(abs(float(baseline[name]) - x))
                assert len(rms) == int(baseline["modes"])
                verified[regime, case, arm] = vals
    for row in cells(rpt / "paired.csv"):
        k = (row["task_id"], row["engine"])
        if ("native", *k) not in verified or ("nominal", *k) not in verified:
            continue
        a, b = verified["native", *k], verified["nominal", *k]
        for m in a:
            residuals.append(abs((a[m] - b[m]) - float(row["delta_" + m])))
        residuals.append(
            abs(
                (a["top1_A"] - b["top1_A"])
                - (a["oracle_A"] - b["oracle_A"] + a["regret_A"] - b["regret_A"])
            )
        )
    assert max(residuals) < 1e-10
    (rpt / "verification.json").write_text(
        json.dumps(
            dict(
                replayed_nonempty_cells=len(verified),
                paired_keys=len(stage),
                max_independent_RMSD_or_paired_delta_A=max(residuals),
                reference="same fixed recipient-frame chemical symmetry mappings",
            ),
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for k in ("old", "fresh", "results"):
        p.add_argument(k, type=Path)
    a = p.parse_args()
    check(a.old, a.fresh, a.results)
