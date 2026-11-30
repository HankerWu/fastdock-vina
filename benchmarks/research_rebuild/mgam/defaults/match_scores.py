"""Cross budgets on the same four sources and same seed, keeping reference rows out of blind unions."""

import argparse
import csv
from pathlib import Path


def rows(file):
    with file.open() as f:
        return list(csv.DictReader(f))


def run(diag, out):
    m = rows(diag / "members.csv")
    q = rows(diag / "scores.csv")
    members = rows(out / "members.csv")
    native = rows(out / "scores.csv")
    experimental = {
        r["task"]: float(r["local_reference_score"])
        for r in rows(diag / "directions.csv")
    }
    prepared = {
        r["task"]: float(r["local_fixed"])
        for r in rows(diag / "manifold/directions.csv")
    }
    rows_out = []
    for task in sorted(experimental):
        for label, parents, scores in (("nominal", m, q), ("native", members, native)):
            subset = [
                r
                for r in parents
                if r["task"] == task
                and r["seed"] == "410017"
                and r["arm"] in {"official", "parent", "stable", "halton"}
            ]
            assert {r["arm"] for r in subset} == {
                "official",
                "parent",
                "stable",
                "halton",
            }
            ids = {r["id"] for r in subset}
            bank = sorted(
                (r for r in scores if r["task"] == task and r["id"] in ids),
                key=lambda r: (float(r["fixed"]), r["id"]),
            )
            assert len(bank) == len(ids)
            energies = [float(r["fixed"]) for r in bank]
            errors = [float(r["rmsd_A"]) for r in bank]
            near = [i for i, d in enumerate(errors) if d <= 2]
            far = [i for i, d in enumerate(errors) if d > 5]
            info = dict(
                task=task,
                regime=label,
                released=len(subset),
                unique=len(ids),
                min_fixed=min(energies),
                top1_A=errors[0],
                oracle_A=min(errors),
                near=len(near),
                far=len(far),
                first_near_rank=near[0] + 1 if near else None,
                best_near_minus_far=energies[near[0]] - energies[far[0]]
                if near and far
                else None,
            )
            for key, ref in (
                ("experimental_local", experimental[task]),
                ("prepared_local", prepared[task]),
            ):
                info[key + "_rank"] = 1 + sum(e < ref for e in energies)
                info[key + "_minus_best"] = ref - min(energies)
            rows_out.append(info)
    with (out / "paired_union.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows_out[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows_out)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("diagnostics", type=Path)
    p.add_argument("common", type=Path)
    a = p.parse_args()
    run(a.diagnostics, a.common)
