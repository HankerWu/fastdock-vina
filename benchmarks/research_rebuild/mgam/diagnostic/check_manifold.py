"""Replay a realizable pose by independently rotating one bond at a time with Rodrigues' formula."""

import argparse
import csv
import json
import math
import tarfile
from pathlib import Path

import numpy as np
from replay import atom_data


def verify(source, diagnostics, folder):
    with (folder / "directions.csv").open() as stream:
        summary = {r["task"]: r for r in csv.DictReader(stream)}
    with (folder / "fits.csv").open() as stream:
        fits = list(csv.DictReader(stream))
    with (diagnostics / "scores.csv").open() as stream:
        blind = list(csv.DictReader(stream))
    max_coord, max_rms, max_energy = 0.0, 0.0, 0.0
    with tarfile.open(source) as orig, tarfile.open(folder / "raw.tar.xz") as arc:

        def load(f, p):
            return f.extractfile(p).read().decode()

        for t in json.loads(load(orig, "freeze.json"))["tasks"]:
            case = t["task_id"]
            r = summary[case]
            path = "raw/" + case + "/"
            p = load(orig, "inputs/" + t["ligand"])
            ref = json.loads(load(orig, "inputs/" + t["reference"]))
            _, raw = atom_data(p)
            xyz = {k: np.array(v) for k, v in raw.items()}
            receipt = json.loads(load(arc, path + "fit.json"))
            angles = iter(receipt["angles_rad"])
            # Apply each branch to every enclosed coordinate, reading its extent directly from the text.
            lines = p.splitlines()
            for pos, line in enumerate(lines):
                if not line.startswith("BRANCH"):
                    continue
                aa, bb = map(int, line.split()[1:])
                v = xyz[bb] - xyz[aa]
                v = v / np.linalg.norm(v)
                rad = next(angles)
                cc, ss = math.cos(rad), math.sin(rad)
                children = []
                for l in lines[pos + 1 :]:
                    if l.startswith("ENDBRANCH") and tuple(map(int, l.split()[1:])) == (
                        aa,
                        bb,
                    ):
                        break
                    if l.startswith(("ATOM", "HETATM")):
                        children.append(int(l[6:11]))
                center = xyz[aa].copy()
                for i in children:
                    z = xyz[i] - center
                    xyz[i] = (
                        center
                        + cc * z
                        + ss * np.cross(v, z)
                        + (1 - cc) * v * np.dot(v, z)
                    )
            rot = np.array(receipt["row_rotation"])
            shift = np.array(receipt["translation_A"])
            _, stored = atom_data(load(arc, path + "fit.pdbqt"))
            assert xyz.keys() == stored.keys()
            delta = max(np.max(abs(xyz[i] @ rot + shift - stored[i])) for i in xyz)
            max_coord = max(max_coord, float(delta))
            assert delta <= 0.000501 and abs(np.linalg.det(rot) - 1) < 1e-10
            assert (
                abs(
                    min(float(q["rmsd_A"]) for q in fits if q["task"] == case)
                    - float(r["best_continuous_fit_A"])
                )
                < 1e-10
            )
            ref_modes = np.array(ref["references"])
            arr = []
            for label in ("fit", "local"):
                _, co = atom_data(load(arc, path + label + ".pdbqt"))
                arr = np.array([co[k] for k in ref["serials"]])
                rms = min(
                    math.sqrt(np.linalg.norm(arr - v) ** 2 / len(arr))
                    for v in ref_modes
                )
                max_rms = max(max_rms, abs(rms - float(r[label + "_A"])))
            es = [
                float(l.split()[2])
                for l in load(arc, path + "score.log").splitlines()
                if l.startswith("POSE ")
            ]
            assert len(es) == 2
            for label, en in zip(("fit", "local"), es):
                vals = [
                    float(v["fixed"])
                    for v in blind
                    if v["task"] == case and v["role"] == "blind"
                ]
                rank = 1 + sum(v < en for v in vals)
                assert (
                    rank == int(r[label + "_rank"])
                    and abs((en - min(vals)) - float(r[label + "_minus_best"])) < 1e-12
                )
                cli = float(
                    next(
                        l.split(":")[1].split()[0]
                        for l in load(arc, path + label + "_cli.log").splitlines()
                        if l.startswith("Estimated Free Energy")
                    )
                )
                max_energy = max(max_energy, abs(cli - en))
    assert max_rms < 1e-10 and max_energy <= 0.00051
    outcome = dict(
        fit_directions=len(summary),
        trial_rows=len(fits),
        max_coordinate_component_delta_A=max_coord,
        max_rmsd_delta_A=max_rms,
        max_rounded_CLI_delta_kcal_mol=max_energy,
    )
    (folder / "verification.json").write_text(json.dumps(outcome, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for k in ("source", "diagnostics", "folder"):
        p.add_argument(k, type=Path)
    a = p.parse_args()
    verify(a.source, a.diagnostics, a.folder)
