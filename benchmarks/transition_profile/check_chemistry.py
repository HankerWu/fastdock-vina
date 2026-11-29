"""Compare recovered raw-input preparations with frozen PDBQT atoms beyond byte hashes."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import tarfile

import numpy as np

HERE = Path(__file__).resolve().parent


def atoms(data):
    records = []
    for line in data.decode().splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            key = (int(line[6:11]), line[12:16].strip(), line[17:26].strip())
            xyz = tuple(float(line[i : i + 8]) for i in (30, 38, 46))
            charge, atype = line[66:].split()
            records.append((key, xyz, float(charge), atype))
    return records


def audit(out):
    frozen = HERE.parent / "cubic_grid/human_panel/prepared.tar.xz"
    rec = json.loads((out / "chemistry.json").read_text())
    with tarfile.open(frozen) as orig, tarfile.open(out / "chemistry.tar.xz") as new:
        rows = []
        for d in rec["records"]:
            for name in ("ligand.pdbqt", "receptor.pdbqt"):
                path = d["pdb"] + "/" + name
                a, b = [t.extractfile(path).read() for t in (orig, new)]
                assert d[name]["frozen"] == hashlib.sha256(a).hexdigest()
                assert d[name]["output"] == hashlib.sha256(b).hexdigest()
                src, dst = atoms(a), atoms(b)
                ids = [r[0] for r in src] == [r[0] for r in dst]
                row = dict(
                    pdb=d["pdb"],
                    file=name,
                    same_bytes=a == b,
                    source_n=len(src),
                    rebuilt_n=len(dst),
                    same_ordered_identifiers=ids,
                    same_typed_charged_coordinates=src == dst,
                    max_abs_xyz_A=None,
                    max_abs_charge=None,
                    same_atom_types=None,
                    heavy_shape_rmsd_aligned_A=None,
                )
                if ids:
                    x, y = [np.array([t[1] for t in z]) for z in (src, dst)]
                    row["max_abs_xyz_A"] = np.max(abs(x - y))
                    row["max_abs_charge"] = max(
                        abs(v[2] - w[2]) for v, w in zip(src, dst)
                    )
                    row["same_atom_types"] = all(v[3] == w[3] for v, w in zip(src, dst))
                    if name == "ligand.pdbqt" and row["same_atom_types"]:
                        idx = [i for i, v in enumerate(src) if v[3] not in ("H", "HD")]
                        x, y = x[idx], y[idx]
                        x, y = x - x.mean(0), y - y.mean(0)
                        u, s, vt = np.linalg.svd(x.T @ y)
                        rot = u @ np.diag([1, 1, np.sign(np.linalg.det(u @ vt))]) @ vt
                        row["heavy_shape_rmsd_aligned_A"] = np.sqrt(
                            ((x @ rot - y) ** 2).sum(axis=1).mean()
                        )
                rows.append(row)
    return rows


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("out", type=Path, nargs="?", default=HERE / "results")
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args()
    rows = audit(a.out)
    path = a.out / "chemical_identity.csv"
    if a.write:
        with path.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    else:
        old = list(csv.DictReader(path.open()))
        assert old == [
            {k: "" if v is None else str(v) for k, v in r.items()} for r in rows
        ]
    print("20 preparations verified against raw rebuilt and archived PDBQT.")
