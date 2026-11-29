"""Recalculate common-tape, proposal-level and survival statistics from actual native events."""

import argparse
import itertools
import json
from pathlib import Path
import statistics
import numpy as np

from fixed_pools import ARMS, BASE, CASES, metrics, run


def native(file):
    trajectories, ends = [], {"I": [], "O": [], "F": []}
    for line in file.open():
        f = line.rstrip("\n").split("\t")
        key = f[0]
        if key == "T":
            trajectories.append([])
        elif key in ends:
            ends[key].append(f)
        else:
            steps = trajectories[-1]
            if key == "S":
                steps.append({"M": []})
            if int(f[1]) != len(steps) - 1:
                raise ValueError(line)
            if key == "M":
                steps[-1]["M"].append(f)
            else:
                steps[-1][key] = f
    return trajectories, ends


def rmsd_reader(task, data):
    serials, refs = metrics.references(data / task["reference"])
    atoms = [
        int(l[6:11])
        for l in (data / task["ligand"]).read_text().splitlines()
        if l.startswith(("ATOM  ", "HETATM")) and l.split()[-1] not in {"H", "HD", "HS"}
    ]
    if set(serials) != set(atoms):
        raise ValueError("Ligand/reference graph mismatch")
    order = [atoms.index(i) for i in serials]

    def rmsd(fields):
        xyz = np.fromstring(fields[8], dtype=int, sep=" ").reshape(-1, 3)[order] / 1000
        return float(np.sqrt(np.mean(np.sum((refs - xyz) ** 2, axis=2), axis=1).min()))

    return rmsd


def compare_state(a, b):
    for phase in ("S", "P", "H", "A", "D", "M"):
        if phase == "A":
            different = ("A" in a) != ("A" in b)
        elif phase == "M":
            different = [r[2:4] for r in a["M"]] != [r[2:4] for r in b["M"]]
        elif phase == "P":
            different = a["P"][3] != b["P"][3]
        else:
            different = a.get(phase, [])[2:4] != b.get(phase, [])[2:4]
        if different:
            return phase
    return None


def addstage(row, name, errors):
    r = list(errors)
    row.update(
        {
            name + "_n": len(r),
            name + "_near": sum(x <= 2 for x in r),
            name + "_best": min(r, default=None),
        }
    )


def analyze(a):
    targets = {t["task_id"]: t for t in run.rows(BASE / "panel/tasks.csv")}
    tables = {
        k: [] for k in ("stages", "first_split", "cross_solves", "published", "tapes")
    }
    for case in CASES:
        site = a.raw / case
        measure = rmsd_reader(targets[case], a.data)
        coords = {k: native(site / k / "path.tsv") for k in ARMS}
        for path in sorted((site / "common_words").iterdir()):
            whole = path.read_bytes()
            reads = {}
            for arm in ARMS:
                used = (site / arm / "words" / path.name).read_bytes()
                if not whole.startswith(used):
                    raise ValueError(path)
                reads[arm + "_words"] = used.count(b"\n")
            tables["tapes"].append(
                dict(
                    case=case,
                    mt_seed=path.name,
                    union_words=whole.count(b"\n"),
                    **reads,
                )
            )
        for tid, (old, new) in enumerate(
            zip(coords[ARMS[0]][0], coords[ARMS[1]][0]), 1
        ):
            row = dict(case=case, trajectory=tid, common_steps=min(len(old), len(new)))
            for i, (x, y) in enumerate(zip(old, new)):
                phase = compare_state(x, y)
                if phase:
                    row.update(
                        step=i,
                        phase=phase,
                        identical_source=x["S"][2:4] == y["S"][2:4],
                        identical_proposal=x["P"][3] == y["P"][3],
                        old_E=x["H"][2],
                        fixed_E=y["H"][2],
                        old_rmsd=measure(x["H"]),
                        fixed_rmsd=measure(y["H"]),
                    )
                    break
            tables["first_split"].append(row)
        for arm, (trajectories, ends) in coords.items():
            local = site / arm
            for name in ("path.tsv", "record/pose.pdbqt"):
                repeated = {
                    "path.tsv": "replay.tsv",
                    "record/pose.pdbqt": "replay/pose.pdbqt",
                }[name]
                if run.sha(local / name) != run.sha(local / repeated):
                    raise ValueError(f"{local}: unequal {name}/{repeated}")
            origins = {}
            for tid, steps in enumerate(trajectories, 1):
                row = dict(case=case, driver=arm, trajectory=tid)
                addstage(row, "proposal", (measure(s["Q"]) for s in steps))
                addstage(row, "hunt", (measure(s["H"]) for s in steps))
                addstage(row, "accepted", (measure(s["H"]) for s in steps if "A" in s))
                addstage(row, "save", (measure(s["D"]) for s in steps if "D" in s))
                previous, inserted, removed, errors = set(), [], [], {}
                for i, s in enumerate(steps):
                    if "D" not in s:
                        continue
                    state = s["D"][3]
                    errors[state] = measure(s["D"])
                    after = {m[3] for m in s["M"]}
                    added = after - previous
                    if not added <= {state}:
                        raise ValueError("Pool gained an unrelated state")
                    for m in added:
                        inserted.append(errors[m])
                        origins[m] = (tid, i, errors[m])
                    removed += [errors[m] for m in previous - after]
                    previous = after
                addstage(row, "inserted", inserted)
                addstage(row, "evicted", removed)
                addstage(row, "terminal_pool", (errors[m] for m in previous))
                tables["stages"].append(row)
            refined = {f[3]: int(f[1]) for f in ends["O"]}
            merged = {int(f[1]): f[3] for f in ends["I"]}
            task = targets[case]
            serials, refs = metrics.references(a.data / task["reference"])
            models = list(metrics.models(local / "record/pose.pdbqt", serials))
            if len(ends["F"]) < len(models):
                raise ValueError("A published rank is absent from the final trace")
            pdbqt_serials = [
                int(line[6:11])
                for line in (a.data / task["ligand"]).read_text().splitlines()
                if line.startswith(("ATOM  ", "HETATM"))
                and line.split()[-1] not in {"H", "HD", "HS"}
            ]
            atom_order = [pdbqt_serials.index(number) for number in serials]
            for rank, energy, xyz in models:
                f = ends["F"][rank - 1]
                if int(f[1]) + 1 != rank or abs(float(f[2]) - energy) > 0.00051:
                    raise ValueError(
                        "Native rank or rounded score disagrees with final trace"
                    )
                rms = float(
                    np.sqrt(np.mean(np.sum((refs - xyz) ** 2, axis=2), axis=1).min())
                )
                ix = refined[f[3]]
                observed = np.fromstring(ends["O"][ix][8], dtype=int, sep=" ").reshape(
                    -1, 3
                )[atom_order]
                if not np.array_equal(observed, np.rint(xyz * 1000).astype(int)):
                    raise ValueError(
                        "Published coordinates do not match their selected refinement"
                    )

                tid, step, saverms = origins[merged[ix]]
                tables["published"].append(
                    dict(
                        case=case,
                        driver=arm,
                        rank=rank,
                        trajectory=tid,
                        step=step,
                        saved_A=saverms,
                        refined_A=measure(ends["O"][ix]),
                        released_A=rms,
                        score=energy,
                    )
                )
            steps = list(itertools.chain.from_iterable(trajectories))
            paired = {}
            for solver in ARMS:
                lines = [
                    l.rstrip("\n").split("\t")
                    for l in (local / (solver + ".shadow")).open()
                ]
                if len(lines) != len(steps) or any(
                    int(r[1]) != i for i, r in enumerate(lines)
                ):
                    raise ValueError(f"Missing shadow rows for {arm} {solver}")
                if arm == solver and any(
                    r[2:] != s["H"][2:] for r, s in zip(lines, steps)
                ):
                    raise ValueError("Locked same-solver shadow disagrees")
                paired[solver] = lines
            old, fixed = [paired[s] for s in ARMS]
            row = dict(case=case, source=arm, same_solver_exact=len(steps))
            for k, v in paired.items():
                addstage(row, k, map(measure, v))
                row[k + "_evals"] = sum(int(r[4]) for r in v)
                row[k + "_exhausted"] = sum(int(r[5]) for r in v)
                row[k + "_nondescent_guard"] = sum(int(r[6]) for r in v)
            change = [float(y[2]) - float(x[2]) for x, y in zip(old, fixed)]
            row.update(
                equal_conformations=sum(x[3] == y[3] for x, y in zip(old, fixed)),
                delta_energy_median=statistics.median(change),
                energy_lower=sum(v < -1e-7 for v in change),
                energy_higher=sum(v > 1e-7 for v in change),
            )
            tables["cross_solves"].append(row)
    a.out.mkdir(parents=True, exist_ok=True)
    for name, rows in tables.items():
        metrics.write(a.out / (name + ".csv"), rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("data", "raw", "out"):
        p.add_argument("--" + key, required=True, type=Path)
    analyze(p.parse_args())
