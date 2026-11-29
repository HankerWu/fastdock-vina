"""Re-evaluate every archived endpoint and check a full-system Cartesian derivative."""

import argparse
import csv
import gzip
import hashlib
import json
import resource
import time
from pathlib import Path

import numpy as np
from openmm import unit
from run import ARMS, K, context


def audit(prepared, runs):
    tick = time.perf_counter(), time.process_time()
    data = np.load(prepared / "inputs.npz")
    meta = json.loads((prepared / "preparation.json").read_text())
    result = {}
    ids = data["id"].tolist()
    for arm in ARMS:
        model = "wet" if arm in ("fixed", "responsive") else "dry"
        system_file = prepared / (model + ".xml.gz")
        assert (
            hashlib.sha256(gzip.decompress(system_file.read_bytes())).hexdigest()
            == meta["systems"][model]["sha256"]
        )
        engine = context(system_file, "CPU")
        reference = context(system_file, "Reference")

        def epot(ctx, groups=-1):
            return (
                ctx.getState(getEnergy=True, groups=groups)
                .getPotentialEnergy()
                .value_in_unit(unit.kilojoules_per_mole)
            )

        residual = []
        for archive in sorted(runs.glob(arm + "-*.npz")):
            raw = np.load(archive)
            log = list(csv.DictReader(archive.with_suffix(".csv").open()))
            for uid, mobile_coords, row in zip(
                raw["ids"], raw["coordinates"], log, strict=True
            ):
                if not np.isfinite(float(row["energy"])):
                    assert np.isnan(mobile_coords).all()
                    continue
                base = data[model + "_base"].copy()
                n_lig = data["ligands"].shape[1]
                base[-n_lig:] = data["ligands"][ids.index(uid)]
                pos = base.copy()
                mobile = raw["mobile"]
                pos[mobile] = mobile_coords
                nonh = mobile[data[model + "_is_heavy"][mobile]]
                rest = 0.5 * K * np.square(pos[nonh] - base[nonh]).sum()
                backend = reference if row.get("platform") == "Reference" else engine
                backend.setPositions(pos)
                diff = epot(backend) + rest - float(row["energy"])
                residual.append(float(diff))
                if uid != ids[0]:
                    continue
                reference.setPositions(pos)
                ref_energy = epot(reference)
                system = engine.getSystem()
                groups = {
                    f"{i}.{f.getName()}": epot(reference, {i})
                    for i, f in enumerate(system.getForces())
                }
                assert np.isclose(
                    ref_energy, sum(groups.values()), rtol=1e-10, atol=1e-6
                )
                atom = len(pos) - n_lig + data["heavy"][0]
                delta = 1e-6

                def objective(sign):
                    moved = pos.copy()
                    moved[atom, 0] += sign * delta
                    reference.setPositions(moved)
                    return (
                        epot(reference)
                        + 0.5 * K * np.square(moved[nonh] - base[nonh]).sum()
                    )

                g_fd = (objective(1) - objective(-1)) / (2 * delta)
                reference.setPositions(pos)
                g = (
                    -reference.getState(getForces=True)
                    .getForces(asNumpy=True)
                    .value_in_unit(unit.kilojoules_per_mole / unit.nanometer)[atom, 0]
                    + K * (pos - base)[atom, 0]
                )
                assert np.isclose(g, g_fd, rtol=1e-5, atol=2e-3), (g, g_fd)
                result[arm] = dict(
                    id=str(uid),
                    reference_kJ_mol=ref_energy,
                    cpu_minus_reference_kJ_mol=epot(engine) - ref_energy,
                    forces_kJ_mol=groups,
                    numeric_gradient=float(g_fd),
                    analytic_gradient=float(g),
                )
        assert len(residual) > 0 and np.max(np.abs(residual)) < 0.2
        result[arm].update(
            n=len(residual),
            all_endpoint_replay_max_abs_kJ_mol=float(np.max(np.abs(residual))),
        )
    result["resources"] = dict(
        wall_s=time.perf_counter() - tick[0],
        cpu_s=time.process_time() - tick[1],
        peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    )
    return result


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for k in ("prepared", "runs", "out"):
        ap.add_argument(k, type=Path)
    args = ap.parse_args()
    args.out.write_text(json.dumps(audit(args.prepared, args.runs), indent=2) + "\n")
