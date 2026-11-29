"""Optimize the registered mobile Cartesian coordinates on four matched full systems."""

import argparse
import csv
import gzip
import json
from pathlib import Path
import resource
import time

import numpy as np
import openmm as mm
from openmm import unit
from scipy.optimize import minimize

ARMS = ("ligand", "joint", "fixed", "responsive")
K = 418.4


def context(path, platform):
    s = mm.XmlSerializer.deserialize(gzip.decompress(path.read_bytes()).decode())
    plat = mm.Platform.getPlatformByName(platform)
    return mm.Context(s, mm.VerletIntegrator(0.001), plat)


def run(prepared, out, arm, start, stop, platform="CPU"):
    tick = time.perf_counter(), time.process_time()
    out.mkdir(exist_ok=True, parents=True)
    wet = arm in ("fixed", "responsive")
    model = "wet" if wet else "dry"
    x = np.load(prepared / "inputs.npz")
    base = x[model + "_base"]
    ids = x["id"]
    n_lig = x["ligands"].shape[1]
    lig = np.arange(len(base) - n_lig, len(base))
    side = x[model + "_side"]
    water = x[model + "_water"]
    movable = np.sort(
        np.concatenate(
            [lig, side if arm != "ligand" else [], water if arm == "responsive" else []]
        ).astype(int)
    )
    heavy = x[model + "_is_heavy"][movable]
    ctx = context(prepared / (model + ".xml.gz"), platform)
    prefix = f"{arm}-{start:02d}-{stop:02d}"
    costs = []
    coordinates = []
    for j in range(start, min(stop, len(ids))):
        marker = time.process_time(), time.perf_counter()
        full = base.copy()
        full[lig] = x["ligands"][j]
        x0 = full[movable].copy()

        def calc(vec):
            full[movable] = vec.reshape(-1, 3)
            ctx.setPositions(full)
            state = ctx.getState(getEnergy=True, getForces=True)
            physical = state.getPotentialEnergy().value_in_unit(
                unit.kilojoules_per_mole
            )
            delta = full[movable] - x0
            disp = delta[heavy]
            restraint = 0.5 * K * float(np.square(disp).sum())
            g = -state.getForces(asNumpy=True).value_in_unit(
                unit.kilojoules_per_mole / unit.nanometer
            )[movable]
            g[heavy] += K * disp
            return physical + restraint, g.ravel(), physical, restraint

        attempts = 0
        before = float("nan")

        def objective(v):
            nonlocal attempts
            attempts += 1
            e, g, _, _ = calc(v)
            return e, g

        try:
            before = calc(x0.ravel())[0]
            res = minimize(
                objective,
                x0.ravel(),
                jac=True,
                method="L-BFGS-B",
                options=dict(maxiter=60, maxls=50, ftol=1e-12, gtol=1e-4),
            )
            e, g, physical, restraint = calc(res.x)
            if not (
                np.isfinite(g).all() and np.isfinite(e) and np.allclose(res.fun, e)
            ):
                raise FloatingPointError("nonfinite or inconsistent endpoint")
            coordinates.append(full[movable].copy())
            maxgrad = float(np.max(np.abs(g)))
            nit, status, message = res.nit, res.status, res.message
            eg = attempts + 2
        except (mm.OpenMMException, FloatingPointError) as err:
            e, physical, restraint, maxgrad = [float("nan")] * 4
            coordinates.append(np.full_like(x0, np.nan))
            nit, status, message = -1, -1, str(err)
            eg = attempts + 1
            ctx = context(prepared / (model + ".xml.gz"), platform)
        costs.append(
            dict(
                id=str(ids[j]),
                arm=arm,
                platform=platform,
                before=before,
                energy=e,
                physical=physical,
                restraint=restraint,
                max_abs_grad=maxgrad,
                nit=nit,
                eg=eg,
                optimizer_status=status,
                message=message,
                cpu_s=time.process_time() - marker[0],
                wall_s=time.perf_counter() - marker[1],
            )
        )
        print(j, arm, eg, nit, round(costs[-1]["wall_s"], 2), flush=True)
    np.savez_compressed(
        out / (prefix + ".npz"),
        mobile=movable,
        coordinates=np.asarray(coordinates),
        ids=ids[start:stop],
    )
    with (out / (prefix + ".csv")).open("w") as f:
        w = csv.DictWriter(f, fieldnames=costs[0].keys())
        w.writeheader()
        w.writerows(costs)
    receipt = dict(
        arm=arm,
        start=start,
        stop=stop,
        cpu_s=time.process_time() - tick[1],
        wall_s=time.perf_counter() - tick[0],
        peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    )
    (out / (prefix + ".json")).write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("prepared", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("arm", choices=ARMS)
    ap.add_argument("--start", type=int, default=0)
    ap.add_argument("--stop", type=int, default=47)
    ap.add_argument("--platform", choices=("CPU", "Reference"), default="CPU")
    run(**vars(ap.parse_args()))
