"""Read raw optimized coordinates and per-process logs and reconstruct the six rankings."""

import argparse
import csv
import json
import resource
import tarfile
import time
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
ARMS = ("ligand", "joint", "fixed", "responsive")
K = 418.4


def read_csv(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def write_csv(path, rows):
    with path.open("w") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def rmsd(lig, heavy, ref):
    return float(
        np.sqrt(np.square(lig[heavy] * 10 - ref).sum(axis=2).mean(axis=1)).min()
    )


def analyze(prepared, runs, out):
    tick = time.perf_counter(), time.process_time()
    out.mkdir(parents=True, exist_ok=True)
    data = np.load(prepared / "inputs.npz")
    meta = json.loads((prepared / "preparation.json").read_text())
    ids = data["id"].tolist()
    with tarfile.open(HERE.parent / "local_response_round/raw.tar.xz") as f:
        from sys import path

        path.insert(0, str(HERE.parent / "optimizer_transition_audit"))
        from measure import reference

        q, r = [
            json.loads(f.extractfile("./fixtures/" + p + "/preparation.json").read())
            for p in ("1RBP", "3FMZ")
        ]
    ref = reference(q, r)
    np.testing.assert_allclose(ref, data["ref_A"], rtol=0, atol=1e-12)
    prior = {
        r["id"]: r
        for r in read_csv(HERE.parent / "physical_reference_round/results/poses.csv")
        if (r["query"], r["receiver"], r["source"]) == ("1RBP", "3FMZ", "historical")
    }
    assert len(ids) == len(prior) == len(set(ids)) == 47 and set(ids) == set(prior)
    tables = {}
    failures = []
    for arm in ARMS:
        model = "wet" if arm in ("fixed", "responsive") else "dry"
        allrows, statics = [], []
        base = data[model + "_base"]
        n_lig = data["ligands"].shape[1]
        lig = np.arange(len(base) - n_lig, len(base))
        heavy = data["heavy"]
        is_heavy = data[model + "_is_heavy"]
        water = data[model + "_water"]
        watery = water[is_heavy[water]]
        side = data[model + "_side"]
        side_heavy = side[is_heavy[side]]
        rec_heavy = np.where(is_heavy[: meta["n_protein"]])[0]
        for coords in sorted(runs.glob(arm + "-*.npz")):
            log = read_csv(coords.with_suffix(".csv"))
            raw = np.load(coords)
            movable = raw["mobile"]
            assert [r["id"] for r in log] == raw["ids"].tolist()
            for row, sub in zip(log, raw["coordinates"], strict=True):
                uid = row["id"]
                initial = base.copy()
                initial[lig] = data["ligands"][ids.index(uid)]
                final = initial.copy()
                final[movable] = sub
                err0 = rmsd(initial[lig], heavy, ref)
                assert abs(err0 - float(prior[uid]["rmsd"])) < 1e-6
                entries = []
                if np.isfinite(float(row["before"])):
                    entries.append(
                        (initial, row["before"], err0, statics, model + "_static")
                    )
                if np.isfinite(float(row["energy"])):
                    err = rmsd(final[lig], heavy, ref)
                    restr = (
                        0.5
                        * K
                        * np.square((final - initial)[movable[is_heavy[movable]]]).sum()
                    )
                    assert np.isclose(
                        restr, float(row["restraint"]), atol=2e-7, rtol=1e-10
                    )
                    assert np.isclose(
                        float(row["physical"]) + restr,
                        float(row["energy"]),
                        atol=2e-7,
                        rtol=0,
                    )
                    assert float(row["energy"]) <= float(row["before"]) + 1e-4
                    entries.append((final, row["energy"], err, allrows, arm))
                else:
                    assert np.isnan(sub).all()
                    failures.append(
                        dict(
                            arm=arm,
                            id=uid,
                            start_rmsd_A=err0,
                            before=row["before"],
                            eg=row["eg"],
                            message=row["message"],
                        )
                    )
                for xyz, e, er, dest, mode in entries:
                    heavy_l = xyz[lig[heavy]]
                    p = cKDTree(xyz[rec_heavy])
                    dw = np.linalg.norm(xyz[watery] - initial[watery], axis=1) * 10
                    dest.append(
                        dict(
                            arm=mode,
                            id=uid,
                            energy_kJ_mol=float(e),
                            rmsd_A=er,
                            start_rmsd_A=err0,
                            ligand_displacement_A=float(
                                np.sqrt(
                                    np.square(heavy_l - initial[lig[heavy]])
                                    .sum(axis=1)
                                    .mean()
                                )
                                * 10
                            ),
                            side_displacement_A=float(
                                np.sqrt(
                                    np.square(xyz[side_heavy] - initial[side_heavy])
                                    .sum(axis=1)
                                    .mean()
                                )
                                * 10
                            ),
                            water_o_rms_shift_A=float(np.sqrt(np.square(dw).mean()))
                            if len(dw)
                            else 0.0,
                            water_o_max_shift_A=float(dw.max()) if len(dw) else 0.0,
                            closest_ligand_protein_A=float(
                                p.query(heavy_l)[0].min() * 10
                            ),
                            closest_ligand_water_o_A=float(
                                cKDTree(xyz[watery]).query(heavy_l)[0].min() * 10
                            )
                            if len(watery)
                            else "",
                        )
                    )
        assert len(allrows) + sum(r["arm"] == arm for r in failures) == len(ids)
        sort = lambda v: sorted(v, key=lambda r: (r["energy_kJ_mol"], r["id"]))
        tables[arm] = sort(allrows)
        key = model + "_static"
        if key in tables:
            for a, b in zip(tables[key], sort(statics), strict=True):
                assert (
                    a["id"] == b["id"]
                    and abs(a["energy_kJ_mol"] - b["energy_kJ_mol"]) < 0.1
                )
        else:
            tables[key] = sort(statics)
    summary, allpose = [], []
    for arm in ("dry_static", "ligand", "joint", "wet_static", "fixed", "responsive"):
        rows = tables[arm]
        for i, r in enumerate(rows, 1):
            allpose.append(dict(rank=i, **r))
        common_ids = set.intersection(*({r["id"] for r in t} for t in tables.values()))
        for support, ranked in (
            ("all_finite", rows),
            ("same_paired", [r for r in rows if r["id"] in common_ids]),
        ):
            err = [r["rmsd_A"] for r in ranked]
            summary.append(
                dict(
                    arm=arm,
                    support=support,
                    registered=len(ids),
                    n=len(ranked),
                    winner=ranked[0]["id"],
                    top1_A=err[0],
                    best3_A=min(err[:3]),
                    best5_A=min(err[:5]),
                    oracle_A=min(err),
                    regret_A=err[0] - min(err),
                    severe=int(err[0] > 5),
                    top1_was_start_A=ranked[0]["start_rmsd_A"],
                    oracle_rank=int(np.argmin(err)) + 1,
                    n_start_le2=sum(r["start_rmsd_A"] <= 2 for r in ranked),
                    n_final_le2=sum(e <= 2 for e in err),
                )
            )
    if failures:
        write_csv(out / "failures.csv", failures)
    write_csv(out / "poses.csv", allpose)
    write_csv(out / "cells.csv", summary)
    receipt = dict(
        wall_s=time.perf_counter() - tick[0],
        cpu_s=time.process_time() - tick[1],
        peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    )
    (out / "cost.json").write_text(json.dumps(receipt, indent=2) + "\n")
    return summary


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for k in ("prepared", "runs", "out"):
        ap.add_argument(k, type=Path)
    analyze(**vars(ap.parse_args()))
