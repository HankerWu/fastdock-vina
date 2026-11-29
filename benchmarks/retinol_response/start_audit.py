"""Trace numerical domain loss at wet starting coordinates on CPU and Reference."""

import argparse
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from openmm import unit
from analyze import write_csv
from run import context


def inventory(prepared, out):
    data = np.load(prepared / "inputs.npz")
    rows = []
    for model in ("dry", "wet"):
        engines = {
            p: context(prepared / (model + ".xml.gz"), p) for p in ("CPU", "Reference")
        }
        n_lig = data["ligands"].shape[1]
        w = data[model + "_water"]
        for j, uid in enumerate(data["id"]):
            pos = data[model + "_base"].copy()
            pos[-n_lig:] = data["ligands"][j]
            dists, water_id = (
                cKDTree(pos[w]).query(pos[-n_lig:]) if len(w) else ([], [])
            )
            row = dict(
                id=uid,
                model=model,
                water_ligand_min_A=float(10 * np.min(dists)) if len(w) else "",
                closest_ligand_template_idx=int(np.argmin(dists)) if len(w) else "",
                closest_water_particle=int(w[water_id[np.argmin(dists)]])
                if len(w)
                else "",
            )
            for platform, ctx in engines.items():
                ctx.setPositions(pos)
                s = ctx.getState(getForces=True, getEnergy=True)
                e = s.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
                f = s.getForces(asNumpy=True).value_in_unit(
                    unit.kilojoules_per_mole / unit.nanometers
                )
                row.update(
                    {
                        platform + "_energy": float(e),
                        platform + "_max_abs_force": float(np.abs(f).max()),
                        platform + "_finite": int(
                            np.isfinite(e) and np.isfinite(f).all()
                        ),
                    }
                )
            rows.append(row)
    write_csv(out, rows)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("prepared", type=Path)
    ap.add_argument("out", type=Path)
    inventory(**vars(ap.parse_args()))
