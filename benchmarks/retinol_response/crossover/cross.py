"""Cross dry/wet solute endpoints with dry, original water and ID-matched relaxed water."""

import argparse
import json
import resource
import sys
import tarfile
import tempfile
import time
from pathlib import Path

import numpy as np
from openmm import unit

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
from analyze import rmsd, write_csv
from recovery import combine
from run import K, context


def evaluate(out):
    tick = time.perf_counter(), time.process_time()
    out.mkdir(parents=True, exist_ok=True)
    prepared = ROOT / "prepared"
    x = np.load(prepared / "inputs.npz")
    ids = x["id"].tolist()
    w = x["wet_water"]
    n_prot = len(x["dry_base"]) - x["ligands"].shape[1]
    n_lig = x["ligands"].shape[1]
    assert np.array_equal(w, np.arange(n_prot, n_prot + len(w)))
    engines = {
        model: context(prepared / (model + ".xml.gz"), "Reference")
        for model in ("dry", "wet")
    }
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        with tarfile.open(ROOT / "raw.tar.xz") as f:
            f.extractall(work, filter="data")
        combine(
            work / "primary",
            work / "reference",
            ROOT / "results/start_audit.csv",
            work / "mix",
        )
        endpoints = {}
        for arm, model in (("joint", "dry"), ("responsive", "wet")):
            for raw in sorted((work / "mix").glob(arm + "-*.npz")):
                block = np.load(raw)
                for uid, coords in zip(block["ids"], block["coordinates"], strict=True):
                    full = x[model + "_base"].copy()
                    full[-n_lig:] = x["ligands"][ids.index(uid)]
                    full[block["mobile"]] = coords
                    endpoints[uid, arm] = full
    rows = []
    for uid in ids:
        for source in ("joint", "responsive"):
            solute = endpoints[uid, source]
            for field in ("dry", "original_water", "responsive_water"):
                model = "dry" if field == "dry" else "wet"
                ctx = engines[model]
                initial = x[model + "_base"].copy()
                initial[-n_lig:] = x["ligands"][ids.index(uid)]
                pos = initial.copy()
                pos[:n_prot] = solute[:n_prot]
                pos[-n_lig:] = solute[-n_lig:]
                if field == "responsive_water":
                    pos[w] = endpoints[uid, "responsive"][w]
                ctx.setPositions(pos)
                physical = (
                    ctx.getState(getEnergy=True)
                    .getPotentialEnergy()
                    .value_in_unit(unit.kilojoules_per_mole)
                )
                rest = (
                    0.5 * K * np.square((pos - initial)[x[model + "_is_heavy"]]).sum()
                )
                assert np.isfinite(physical)
                rows.append(
                    dict(
                        id=uid,
                        solute=source,
                        field=field,
                        physical_kJ_mol=physical,
                        restraint_kJ_mol=rest,
                        total_kJ_mol=physical + rest,
                        rmsd_A=rmsd(pos[-n_lig:], x["heavy"], x["ref_A"]),
                    )
                )
    summary = []
    for source in ("joint", "responsive"):
        for field in ("dry", "original_water", "responsive_water"):
            sub = sorted(
                (r for r in rows if (r["solute"], r["field"]) == (source, field)),
                key=lambda r: (r["total_kJ_mol"], r["id"]),
            )
            assert len(sub) == 47
            for rank, r in enumerate(sub, 1):
                r["rank"] = rank
            errs = [r["rmsd_A"] for r in sub]
            summary.append(
                dict(
                    solute=source,
                    field=field,
                    n=len(sub),
                    winner=sub[0]["id"],
                    top1_A=errs[0],
                    best3_A=min(errs[:3]),
                    best5_A=min(errs[:5]),
                    oracle_A=min(errs),
                    regret_A=errs[0] - min(errs),
                    oracle_rank=int(np.argmin(errs)) + 1,
                    severe=int(errs[0] > 5),
                )
            )
    write_csv(out / "poses.csv", rows)
    write_csv(out / "cells.csv", summary)
    (out / "cost.json").write_text(
        json.dumps(
            dict(
                energy_evaluations=len(rows),
                gradients=0,
                cpu_s=time.process_time() - tick[1],
                wall_s=time.perf_counter() - tick[0],
                peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            ),
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    evaluate(**vars(p.parse_args()))
