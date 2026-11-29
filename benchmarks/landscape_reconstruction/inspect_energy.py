"""Recompute the common-start geometry and compare the complete coordinate gradients."""

import argparse
import json
import tarfile
import tempfile
from pathlib import Path
import numpy as np
from maps import HERE, panel, identity
from evaluate import read
from verify import references


def records(tar, name):
    steps = {}
    for line in tar.extractfile(name).read().decode().splitlines():
        k, step, *fields = line.split("\t")
        steps.setdefault(int(step), {})[k] = fields
    return steps


def inspect(output):
    source = HERE / "energy"
    by = {
        (
            r["query"],
            r["receiver"],
            int(r["seed"]),
            r["donor"],
            r["solver"],
            int(r["worker"]),
            int(r["step"]),
        ): r
        for r in read(source / "points.csv")
    }
    rows = []
    allrows = []
    matched = inside = outside = 0
    maxgrad = maxe = worst = 0.0
    with (
        tempfile.TemporaryDirectory() as temp,
        tarfile.open(source / "raw.tar.xz") as tar,
    ):
        for spec in panel.panel(Path(temp)):
            if spec[0] != "reciprocal":
                continue
            _, fx, q, r, _, seed, _ = spec
            cell = identity(spec)
            ref = references(q, r)
            atomids = [
                int(l[6:11])
                for l in (fx / q["pdb"] / "ligand.pdbqt").read_text().splitlines()
                if l.startswith(("ATOM", "HETATM"))
                and l[77:].strip() not in ("H", "HD", "HS")
            ]
            ix = [atomids.index(i) for i in q["serial"]]
            for donor in ("parent", "prior", "stable"):
                data = {s: [] for s in ("parent", "stable")}
                for w in (1, 2, 3):
                    traces = {
                        s: records(tar, f"{cell}/{donor}/{s}/trace.{w}") for s in data
                    }
                    origsteps = sorted(
                        k[-1]
                        for k in by
                        if k[:-1] == (q["pdb"], r["pdb"], seed, donor, "parent", w)
                    )
                    for i, n in enumerate(origsteps):
                        a, b = traces["parent"][i], traces["stable"][i]
                        assert a["P"] == b["P"]
                        pgrad, bgrad = [np.array(z["G"], float) for z in (a, b)]
                        maxe = max(maxe, abs(pgrad[0] - bgrad[0]))
                        maxgrad = max(
                            maxgrad, float(np.max(np.abs(pgrad[1:] - bgrad[1:])))
                        )
                        matched += 1
                        boxcheck = (
                            np.abs(
                                np.fromstring(a["P"][3], sep=" ").reshape(-1, 3) * 0.001
                                - r["center"]
                            ).max()
                            <= 12
                        )
                        inside += int(boxcheck)
                        outside += int(not boxcheck)
                        for solver, stages in [("parent", a), ("stable", b)]:
                            rec = by[q["pdb"], r["pdb"], seed, donor, solver, w, n]
                            for stage, field in [
                                ("P", "input_rmsd"),
                                ("H", "hunt_rmsd"),
                            ]:
                                coords = (
                                    np.fromstring(stages[stage][3], sep=" ").reshape(
                                        -1, 3
                                    )[ix]
                                    * 0.001
                                )
                                rms = float(
                                    np.sqrt(
                                        np.einsum(
                                            "mij,mij->m", coords - ref, coords - ref
                                        ).min()
                                        / len(ix)
                                    )
                                )
                                worst = max(worst, abs(rms - float(rec[field])))
                            assert float(rec["input_E"]) == float(
                                stages["G"][0]
                            ) and float(rec["hunt_E"]) == float(stages["H"][0])
                            assert (
                                int(rec["hunt_EG"]) == int(stages["H"][1])
                                and int(rec["inside_heavy"]) == boxcheck
                            )
                            data[solver].append(rec)
                for solver, rs in data.items():
                    before = np.array([float(z["input_rmsd"]) for z in rs])
                    after = np.array([float(z["hunt_rmsd"]) for z in rs])
                    rows.append(
                        dict(
                            target=q["target"],
                            query=q["pdb"],
                            receiver=r["pdb"],
                            seed=seed,
                            donor=donor,
                            solver=solver,
                            start=before.mean(),
                            finish=after.mean(),
                            min_start=before.min(),
                            min_finish=after.min(),
                            E_G=np.mean([int(z["hunt_EG"]) for z in rs]),
                            capture=int(np.sum((before > 2) & (after <= 2))),
                            escape=int(np.sum((before <= 2) & (after > 2))),
                            near_after=int(np.sum(after <= 2)),
                        )
                    )
    assert matched == 2160 and len(by) == 4320 and worst < 1e-9
    panel.csvfile(output / "cells.csv", rows)
    for donor in ("parent", "prior", "stable"):
        for solver in ("parent", "stable"):
            group = [r for r in rows if r["donor"] == donor and r["solver"] == solver]
            avg = {
                k: float(np.mean([r[k] for r in group]))
                for k in ("start", "finish", "min_start", "min_finish", "E_G")
            }
            count = {
                k: sum(r[k] for r in group) for k in ("capture", "escape", "near_after")
            }
            allrows.append(dict(donor=donor, solver=solver, **avg, **count))
    panel.csvfile(output / "summary.csv", allrows)
    proof = dict(
        common_inputs=matched,
        inside_heavy=inside,
        outside_heavy=outside,
        max_input_energy_difference=maxe,
        max_abs_gradient_component_difference=maxgrad,
        max_independent_RMSD_difference_A=worst,
    )
    (output / "verification.json").write_text(json.dumps(proof, indent=2) + "\n")
    print(json.dumps(proof))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--write", action="store_true")
    if p.parse_args().write:
        inspect(HERE / "energy")
    else:
        with tempfile.TemporaryDirectory() as tmp:
            inspect(Path(tmp))
            for f in Path(tmp).iterdir():
                assert f.read_bytes() == (HERE / "energy" / f.name).read_bytes(), f.name
