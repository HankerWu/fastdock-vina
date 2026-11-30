"""Independent interpolation/enumeration, receptor-frame and OpenMM force checks."""

import argparse
import csv
import gzip
import json
import sys
import tarfile
from pathlib import Path

import numpy as np
from scipy.ndimage import map_coordinates
from scipy.spatial.transform import Rotation

from rigid import (
    KEEP,
    LATTICE,
    SEEDS,
    SIDE,
    STEP,
    PairField,
    canonical,
    csv_out,
    read_force,
)


def validate(bench, results):
    from openmm import Context, Platform, VerletIntegrator, XmlSerializer, unit

    inputs = np.load(bench / "retinol_response/prepared/inputs.npz")
    raw = results / "poses.csv"
    rows = list(csv.DictReader(raw.open()))
    x = np.load(results / "coordinates.npz")["xyz_nm"]
    receipt = json.loads((results / "run.json").read_text())
    heavy = inputs["heavy"]
    frame = canonical(
        inputs["ligands"][inputs["id"].tolist().index(receipt["conformer"])], heavy
    )
    sys.path.insert(0, str(bench / "optimizer_transition_audit"))
    from measure import reference

    with tarfile.open(bench / "local_response_round/raw.tar.xz") as f:
        query, rec = [
            json.load(f.extractfile("./fixtures/" + name + "/preparation.json"))
            for name in ("1RBP", "3FMZ")
        ]
    ref = reference(query, rec)
    errors = []
    cells = []
    for row, pos in zip(rows, x):
        e = min(np.linalg.norm(pos[heavy] * 10 - q) / np.sqrt(len(heavy)) for q in ref)
        errors.append(abs(e - float(row["sym_rmsd_A"])))
    assert max(errors) < 1e-9
    margin = receipt["margin"]
    origin = np.array(receipt["origin_nm"])
    dryxml = bench / "retinol_response/prepared/dry.xml.gz"
    pair = PairField(inputs["dry_base"][:-51], read_force(dryxml))
    field = pair.grid(origin - margin * STEP, receipt["grid_shape"][-1])
    direct_errors = []
    domain = []
    centers = (origin + LATTICE * STEP) * 10
    ref_centers = ref.mean(axis=1)
    ref_shapes = ref - ref_centers[:, None, :]
    continuous = []
    for ref_shape in ref_shapes:
        u, _, vt = np.linalg.svd((frame[heavy] * 10).T @ ref_shape)
        rot = u @ np.diag([1, 1, np.linalg.det(u @ vt)]) @ vt
        continuous.append(
            float(
                np.linalg.norm(frame[heavy] * 10 @ rot - ref_shape)
                / np.sqrt(len(heavy))
            )
        )

    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        shift = Rotation.random(random_state=rng).as_matrix()
        for j, rot in enumerate(Rotation.create_group("O").as_matrix()):
            xyz = frame @ (shift @ rot).T
            ene = np.zeros(len(LATTICE))
            for atom, ch in zip(xyz / STEP + margin, pair.channel_ids):
                ene += map_coordinates(
                    field[ch],
                    (LATTICE + atom).T,
                    order=1,
                    prefilter=False,
                    mode="constant",
                    cval=np.nan,
                )
            assert np.isfinite(ene).all()
            # After unblinding, identify which stage loses reachable reference-like centroids.
            orient_msd = np.mean(
                np.sum((xyz[heavy] * 10 - ref_shapes) ** 2, axis=2), axis=1
            )
            trans_msd = np.sum(
                (centers[:, None, :] - ref_centers[None, :, :]) ** 2, axis=2
            )
            geo = np.sqrt((trans_msd + orient_msd).min(axis=1))
            geom = int(geo.argmin())
            domain.append(
                {
                    "seed": seed,
                    "rotation": j,
                    "grid_points": len(geo),
                    "within2": int(np.sum(geo <= 2)),
                    "closest_A": float(geo[geom]),
                    "coarse_rank_closest": 1 + int(np.sum(ene < ene[geom])),
                    "free_center_A": float(np.sqrt(orient_msd.min())),
                }
            )

            bank = [
                p for p in rows if int(p["seed"]) == seed and int(p["rotation"]) == j
            ]
            for p in bank:
                loc = tuple(int(p[k]) for k in ("tx", "ty", "tz"))
                idx = np.ravel_multi_index(loc, (SIDE,) * 3)
                direct_errors.append(abs(ene[idx] - float(p["coarse_kJ_mol"])))
                np.testing.assert_allclose(
                    x[int(p["id"])],
                    xyz + origin + np.array(loc) * STEP,
                    rtol=0,
                    atol=1e-14,
                )
            expected = np.argsort(ene, kind="stable")[:KEEP]
            retained = np.array(
                [
                    [int(p[k]) for k in ("tx", "ty", "tz")]
                    for p in bank
                    if p["arm"] == "bound"
                ]
            )
            np.testing.assert_array_equal(LATTICE[expected], retained)
    assert max(direct_errors) < 1e-8
    integrator = VerletIntegrator(0.001)
    with gzip.open(dryxml, "rt") as stream:
        system = XmlSerializer.deserialize(stream.read())
    ctx = Context(
        system,
        integrator,
        Platform.getPlatformByName("Reference"),
    )
    full = inputs["dry_base"].copy()

    def potential(pos):
        full[-51:] = pos
        ctx.setPositions(full * unit.nanometer)
        return (
            ctx.getState(getEnergy=True)
            .getPotentialEnergy()
            .value_in_unit(unit.kilojoule_per_mole)
        )

    # A far-translated copy retains all solute terms and has zero intermolecular energy.
    constant = potential(x[0] + np.array([20, 20, 20]))
    check_ids = set()
    for seed in map(str, SEEDS):
        for arm in ("bound", "random"):
            bank = [p for p in rows if p["seed"] == seed and p["arm"] == arm]
            for k in ("coarse_kJ_mol", "hard_kJ_mol"):
                r = sorted(bank, key=lambda p: float(p[k]))
                check_ids.add(int(r[0]["id"]))
                best = r[0]
                rms = np.array([float(p["sym_rmsd_A"]) for p in r])
                cells.append(
                    {
                        "seed": seed,
                        "arm": arm,
                        "ranker": k,
                        "poses": len(r),
                        "winner": int(best["id"]),
                        "top1_A": rms[0],
                        "best3_A": min(rms[:3]),
                        "best5_A": min(rms[:5]),
                        "oracle_A": min(rms),
                        "regret_A": rms[0] - min(rms),
                        "within2": int((rms <= 2).sum()),
                    }
                )
    checks = []
    for i in sorted(check_ids):
        eng = potential(x[i]) - constant
        direct = float(rows[i]["hard_kJ_mol"])
        checks.append(
            {"id": i, "OpenMM": eng, "direct": direct, "abs_delta": abs(eng - direct)}
        )
        np.testing.assert_allclose(eng, direct, rtol=5e-8, atol=1e-4)
    csv_out(results / "domain.csv", domain)
    csv_out(results / "openmm.csv", checks)
    csv_out(results / "summary.csv", cells)
    output = {
        "energies_enumerated": len(SEEDS) * 24 * SIDE**3,
        "orientation_top9_equal": 48,
        "atom_interpolator": "scipy.ndimage.map_coordinates order=1",
        "max_interpolation_delta_kJ_mol": max(direct_errors),
        "max_label_from_archived_receptor_delta_A": max(errors),
        "OpenMM": "Reference platform full dry total minus common far-translated ligand total",
        "unique_ids_tested": len(checks),
        "best_free_rigid_oracle_A": min(continuous),
        "rigid_far_total_kJ_mol": constant,
    }
    (results / "verification.json").write_text(json.dumps(output, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("benchmarks", type=Path)
    p.add_argument("results", type=Path)
    a = p.parse_args()
    validate(a.benchmarks, a.results)
