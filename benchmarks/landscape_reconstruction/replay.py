"""Rerun one locked seed for every eligible external direction in a clean input directory."""

import argparse
import json
import sys
import tarfile
import tempfile
from pathlib import Path
import holdout

sys.path.insert(
    0,
    str(
        Path(__file__).resolve().parents[1]
        / "geometry_comparison/upstream/four_versions"
    ),
)
import run_panel
from evaluate import read
import numpy as np

HERE = Path(__file__).resolve().parent


def run(base, candidate):
    versions = json.loads((HERE / "comparison/builds.json").read_text())["versions"]
    binaries = {
        k: candidate if k == "candidate" else base / k / "vina" for k in versions
    }
    assert all(
        run_panel.digest(v) == versions[k]["binary_sha256"] for k, v in binaries.items()
    )
    pairs = {"KEAP1": ("4XMB", "41P"), "USP7": ("5VS6", "9QD")}
    for fam, extra in pairs.items():
        if extra not in holdout.external_panel.PAIRS[fam]:
            holdout.external_panel.PAIRS[fam].append(extra)
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        with tarfile.open(HERE / "inputs.tar.xz") as tar:
            tar.extractall(tmp / "inputs", filter="data")
        verified = 0
        modes = 0
        for fam in pairs:
            fx = tmp / "inputs" / fam
            cases, _ = holdout.external_panel.structures(fx)
            expected = {r["key"]: r for r in read(HERE / fam / "cells.csv")}
            for q in cases:
                for r in cases:
                    same = q["pdb"] == r["pdb"]
                    ref = (
                        np.array(q["mapped"])
                        if same
                        else run_panel.replay.reciprocal.reference(q, r)
                    )
                    spec = (
                        "cognate" if same else "reciprocal",
                        fx,
                        q,
                        r,
                        ref,
                        291201,
                        12000,
                    )
                    for arm, exe in binaries.items():
                        row, _ = run_panel.dock((arm, exe, tmp, spec))
                        frozen = expected[row["key"]]
                        assert (
                            row["status"] == "ok"
                            and row["pool_sha256"] == frozen["pool_sha256"]
                        )
                        for k in ("hunt_evals", "second_evals", "explicit_evals"):
                            if frozen[k]:
                                assert str(row[k]) == frozen[k]
                        verified += 1
                        modes += row["modes"]
    assert verified == 20
    print(
        json.dumps(
            dict(verified_native_pools=verified, published_modes=modes, seed=291201)
        )
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("base", "candidate"):
        p.add_argument(k, type=lambda x: Path(x).resolve())
    run(**vars(p.parse_args()))
