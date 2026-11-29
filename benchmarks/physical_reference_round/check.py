"""Independent coordinate, energy, nomination and archive checks without Meeko or RDKit."""

import hashlib
import json
import tarfile
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.spatial.distance import cdist
from summarize import read, summarize

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
RESULT = HERE / "results"


def check():
    poses = read(RESULT / "poses.csv")
    positions = np.load(RESULT / "coordinates.npz")
    cost = json.loads((RESULT / "receipt.json").read_text())
    groups = {(r["query"], r["receiver"]): r for r in cost["cells"]}
    assert len(groups) == 10
    with tarfile.open(BENCH / "cubic_grid/human_panel/prepared.tar.xz") as archive:
        metadata = {
            p: json.load(archive.extractfile(p + "/preparation.json"))
            for q, r in groups
            for p in (q, r)
        }
    sources = {
        s: BENCH / path
        for s, path in (
            ("stable", "fork_structure/fixed/fixed"),
            ("candidate", "search_reconstruction_round/fixed"),
        )
    }
    for src, folder in sources.items():
        cells = read(folder / "cells.csv")
        with tarfile.open(folder / "raw.tar.xz") as tar:
            for (q, r), receipt in groups.items():
                (record,) = [
                    v
                    for v in cells
                    if (v["query"], v["receiver"], v["cohort"], v["seed"], v["arm"])
                    == (q, r, "reciprocal", "85231", "candidate")
                ]
                raw = tar.extractfile(record["key"] + ".pdbqt").read()
                assert (
                    hashlib.sha256(raw).hexdigest()
                    == receipt[src + "_pool"]
                    == record["pool_sha256"]
                )
                block_ids = []
                for block in raw.decode().split("ENDMDL\n")[:-1]:
                    coords = [
                        line[6:11] + line[30:54]
                        for line in block.splitlines()
                        if line.startswith(("ATOM  ", "HETATM"))
                    ]
                    block_ids.append(
                        hashlib.sha256("\n".join(coords).encode()).hexdigest()
                    )
                rows = [
                    z
                    for z in poses
                    if (z["query"], z["receiver"], z["source"]) == (q, r, src)
                ]
                assert [
                    z["id"] for z in sorted(rows, key=lambda z: int(z["native"]))
                ] == block_ids
    previous = BENCH / "receptor_pair_audit/results"
    source_scores = read(previous / "scores.csv")
    domain = {}
    for arm in ("cognate", "receiver"):
        domain[arm] = {
            (r["query"], r["receiver"], r["id"]): float(r["fixed"])
            for r in source_scores
            if (r["arm"], r["status"], r["field"]) == ("native", "POSE", arm)
        }
    blind = {
        (r["query"], r["receiver"], r["id"]): float(r["field_rmsd"])
        for r in read(previous / "inputs.csv")
        if (r["field"], r["role"]) == ("receiver", "blind")
    }
    shared = domain["cognate"].keys() & domain["receiver"].keys() & blind.keys()
    observed = {
        (r["query"], r["receiver"], r["id"]): r
        for r in poses
        if r["source"] == "historical"
    }
    assert set(observed) == shared and len(shared) == 541
    for k, z in observed.items():
        assert abs(float(z["rmsd"]) - blind[k]) < 1e-7
        assert float(z["native"]) == domain["receiver"][k]
    max_rms_error = 0
    for q, r in groups:
        query, rec = metadata[q], metadata[r]
        ca = [
            key
            for key in sorted(query["ca"].keys() & rec["ca"].keys())
            if all(
                np.linalg.norm(np.asarray(v["ca"][key]) - v["center"]) < 14
                for v in (query, rec)
            )
        ]
        x, y = [np.array([v["ca"][k] for k in ca]) for v in (query, rec)]
        u, _, vt = np.linalg.svd((x - x.mean(0)).T @ (y - y.mean(0)))
        rot = u @ np.diag([1, 1, np.linalg.det(u @ vt)]) @ vt
        refs = (np.array(query["mapped"]) - x.mean(0)) @ rot + y.mean(0)
        for row in poses:
            if (row["query"], row["receiver"]) != (q, r):
                continue
            xyz = positions[q + "_" + r + "_" + row["id"]][: len(query["serial"])]
            rms = np.sqrt(np.square(xyz - refs).sum(axis=2).mean(axis=1)).min()
            max_rms_error = max(max_rms_error, abs(rms - float(row["rmsd"])))
    assert max_rms_error < 1e-5
    direct = read(RESULT / "direct.csv")
    assert len(direct) == 10
    errors = []
    for row in direct:
        q, r = row["query"], row["receiver"]
        lib = [
            v
            for v in poses
            if (v["source"], v["query"], v["receiver"]) == ("historical", q, r)
        ]
        first = min(lib, key=lambda v: v["id"])
        assert first["id"] == row["id"]
        rec_xyz = positions[r]
        ligand_xyz = positions[q + "_" + r + "_" + first["id"]]
        assert cdist(rec_xyz, ligand_xyz).max() < 1000
        assert cdist(rec_xyz, ligand_xyz + [3000, 0, 0]).min() > 1000
        for i in (1, 2):
            err = (
                float(row[f"joint{i}"])
                - float(row[f"separated{i}"])
                - float(first["vdw"])
                - float(first[f"elec{i}"])
            )
            assert abs(err - float(row[f"error{i}"])) < 1e-6 and abs(err) < 1e-4
            errors.append(abs(err))
    with TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        (tmp / "poses.csv").write_bytes((RESULT / "poses.csv").read_bytes())
        summarize(tmp)
        for name in ("summary.csv", "cells.csv", "interaction.csv"):
            assert (tmp / name).read_bytes() == (RESULT / name).read_bytes()
    print(
        json.dumps(
            {
                "rows": len(poses),
                "unique_coordinates": len(positions.files) - 10,
                "directions": len(groups),
                "native_full_complex_checks": len(errors),
                "max_energy_error_kcal_mol": max(errors),
                "max_coordinate_rms_error_A": max_rms_error,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    check()
