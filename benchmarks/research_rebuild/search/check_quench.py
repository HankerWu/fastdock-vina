"""Reconstruct both local-refinement outcomes from the archived executable outputs."""

import argparse
import csv
import json
import re
import tarfile
from pathlib import Path

import numpy as np

from rigid import csv_out


def verify(bench, folder):
    data = np.load(bench / "retinol_response/prepared/inputs.npz")
    with tarfile.open(bench / "local_response_round/raw.tar.xz") as f:
        serials = json.load(f.extractfile("./fixtures/1RBP/preparation.json"))["serial"]
        center = json.load(f.extractfile("./fixtures/3FMZ/preparation.json"))["center"]
    with (folder / "poses.csv").open() as f:
        rows = list(csv.DictReader(f))
    with tarfile.open(folder / "raw.tar.xz") as archive:

        def content(path):
            return archive.extractfile(path).read().decode()

        def atoms(text):
            return {
                int(s[6:11]): np.array([float(s[k : k + 8]) for k in (30, 38, 46)])
                for s in text.splitlines()
                if s.startswith(("ATOM", "HETATM"))
            }

        outside = []
        for row in rows:
            pref = f"raw/{int(row['id']):04d}/"
            start = atoms(content(pref + "ligand.pdbqt"))
            log = content(pref + "run.log")
            delta = np.array([start[i] for i in serials]) - center
            oob = np.max(abs(delta)) > 12.0001
            outside.append(bool(oob))
            assert oob == bool(int(row["returncode"]))
            if oob:
                assert "outside the grid box" in log and row["sym_rmsd_A"] == ""
                continue
            co = atoms(content(pref + "pose.pdbqt"))
            xyz = np.array([co[i] for i in serials])
            rms = min(
                np.sqrt(np.sum((xyz - ref) ** 2) / len(xyz)) for ref in data["ref_A"]
            )
            assert abs(float(row["sym_rmsd_A"]) - rms) < 1e-10
            e = sum(
                map(
                    float,
                    re.findall(
                        r"^\([12]\) Final [^:]+:\s*([-+0-9.eE]+)", log, re.MULTILINE
                    ),
                )
            )
            assert abs(float(row["energy_kcal_mol"]) - e) < 1e-9
    cells = []
    for seed, arm in sorted({(r["seed"], r["arm"]) for r in rows}):
        g = [r for r in rows if (r["seed"], r["arm"]) == (seed, arm)]
        pred = sorted(
            (r for r in g if int(r["returncode"]) == 0),
            key=lambda r: float(r["energy_kcal_mol"]),
        )
        d = [float(r["sym_rmsd_A"]) for r in pred]
        cells.append(
            {
                "seed": seed,
                "arm": arm,
                "requested": len(g),
                "poses": len(d),
                "empty": int(not d),
                "top1_A": d[0] if d else None,
                "best3_A": min(d[:3]) if d else None,
                "best5_A": min(d[:5]) if d else None,
                "oracle_A": min(d) if d else None,
                "regret_A": d[0] - min(d) if d else None,
                "wall_s": sum(float(r["wall_s"]) for r in g),
                "cpu_s": sum(float(r["cpu_s"]) for r in g),
                "peak_RSS_KiB": max(int(r["peak_rss_KiB"]) for r in g),
            }
        )
    csv_out(folder / "summary.csv", cells)
    print(folder.name, len(rows), sum(outside))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("benchmarks", type=Path)
    p.add_argument("directories", nargs="+", type=Path)
    a = p.parse_args()
    for path in a.directories:
        verify(a.benchmarks, path)
