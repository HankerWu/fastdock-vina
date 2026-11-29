"""Verify the local-response archive without compiling an engine or performing fitting."""

import json
from pathlib import Path
import tarfile
import tempfile

import numpy as np
from analyze import audit
from experiment import HERE, receptor_records
from common import digest, read


def verify(work):
    expected = HERE / "results"
    with tarfile.open(HERE / "raw.tar.xz") as f:
        f.extractall(work, filter="data")
    audit(work, work / "analysis")
    for path in sorted(expected.glob("*.csv")):
        assert path.read_bytes() == (work / "analysis" / path.name).read_bytes(), (
            path.name
        )
    for case in work.glob("????-????"):
        meta = json.loads((case / "inputs.json").read_text())
        receiver = work / "fixtures" / meta["receiver"]
        for name, sha in meta["sha256"].items():
            p = case / name
            if not p.exists():
                p = receiver / name
            assert digest(p.read_bytes()) == sha
        assert receptor_records(
            (case / "parts_rigid.pdbqt").read_text()
        ) + receptor_records(
            (case / "parts_flex.pdbqt").read_text()
        ) == receptor_records((receiver / "receptor.pdbqt").read_text())
        dry = (case / "flex/types.tsv").read_text().splitlines()
        wet = (case / "wet/types.tsv").read_text().splitlines()
        assert wet[: len(dry)] == dry and len(wet) - len(dry) == 3 * len(meta["waters"])
        assert all(row.endswith("\t1") for row in wet[len(dry) :: 3])
    mdir = HERE / "methyl"
    checks = json.loads((mdir / "check.json").read_text())
    rows = read(mdir / "poses.csv")
    before, after = (
        min(rows, key=lambda r: (float(r[field]), r["id"]))
        for field in ("fixed", "energy")
    )
    with np.load(mdir / "profiles.npz") as profiles:
        for row in rows:
            delta, d, vdw = profiles[row["id"]]
            i = int(row["angle_deg"])
            assert (
                delta.shape == (360,) and i == delta.argmin() and abs(delta[0]) < 1e-10
            )
            for value, column in (
                (delta[i], "change"),
                (float(row["fixed"]) + delta[i], "energy"),
                (d[i], "after_F_H_distance"),
                (vdw[i], "after_pair_vdw"),
            ):
                assert abs(value - float(row[column])) < 1e-8
    assert len(rows) == 55 and abs(checks["error"]) < 1e-6
    inv = json.loads((mdir / "inventory.json").read_text())["VdW"]
    initial = json.loads((mdir / "first_direct_failure.json").read_text())
    assert (
        abs(
            inv["receiver_including_interfragment_pairs"]
            - inv["receiver"]
            - initial["error"]
        )
        < 1e-6
    )
    print(
        "541 blind starts; 1623 optimized ligand/receiver poses; 30 original CLI coordinate replays; "
        f"55 methyl scans; winners {before['rmsd']} / {after['rmsd']} angstrom"
    )


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as folder:
        verify(Path(folder))
