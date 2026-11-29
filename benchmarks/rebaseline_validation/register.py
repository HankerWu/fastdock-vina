"""Materialize the four-source registration from source receipts and original assay/pose tables."""

import argparse
import csv
import io
import json
import statistics
import numpy as np
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
SEARCH = BENCH / "rebaseline_search"
ASSAYS = BENCH / "score_transfer_audit/results/affinity/strata.csv"
ROLES = ("official", "parent", "stable", "candidate")
LABELS = dict(zip(("8eb4040", "05ec6ed", "1c672a8", "research"), ROLES))


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def table(rows):
    f = io.StringIO()
    w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return f.getvalue()


def matched_cost():
    rows = read(HERE / "expanded_cost/cells.csv")
    decisions = json.loads((HERE / "expanded_cost/confirmation.json").read_text())
    planned = sum(len(cells) for cells in decisions.values())
    accepted = {
        (direction, seed)
        for direction, cells in decisions.items()
        for seed, cell in cells.items()
        if cell["accepted"]
    }
    result = []
    for arm in ROLES:
        by_cell = defaultdict(list)
        for r in rows:
            key = (r["query"] + "-" + r["receiver"], r["seed"])
            if r["arm"] == arm and key in accepted:
                by_cell[key].append(r)
        assert set(by_cell) == accepted and all(len(g) == 3 for g in by_cell.values())
        # Each cell contributes once to accuracy. Clocks include all its repeats.
        cells = [g[0] for g in by_cell.values()]
        first = [float(r["first"]) for r in cells]
        metrics = {
            k: statistics.mean(float(r[name]) for r in cells)
            for k, name in [
                ("mean_first", "first"),
                ("mean_best5", "best5"),
                ("mean_best", "best"),
                ("mean_regret", "regret"),
            ]
        }
        result.append(
            dict(
                cohort="FABP4_confirmed_same_cpu",
                arm=arm,
                target="ALL",
                scheduled=planned,
                valid=len(cells),
                **metrics,
                median=statistics.median(first),
                p95=np.quantile(first, 0.95, method="averaged_inverted_cdf"),
                cpu_s=sum(float(r["cpu_s"]) for g in by_cell.values() for r in g),
                wall_s_sum=sum(float(r["wall_s"]) for g in by_cell.values() for r in g)
            )
        )
    return result


def render():
    versions = {}
    for a in ROLES:
        path = (
            SEARCH / "rebuild.json"
            if a == "candidate"
            else HERE / "builds" / (a + ".json")
        )
        obj = json.loads(path.read_text())
        versions[a] = {k: obj[k] for k in ("revision", "src_tree", "binary_sha256")}
        versions[a]["receipt"] = str(path.relative_to(BENCH.parent))
    versions["candidate"][
        "published_source_commit"
    ] = "b31e1cab796d955aec828ca4bd8b877b9029ea3a"
    assays = []
    target_counts = defaultdict(dict)
    for r in read(ASSAYS):
        arm = LABELS.get(r["source"])
        if arm is None or r["method"] != "released":
            continue
        assert r["pairs_scored"] == r["pairs_planned"]
        assays.append(
            dict(
                stage="nominal",
                engine=arm,
                target=r["target"],
                assay=r["assay"],
                receptor=r["receptor"],
                expected_compounds=r["planned"],
                observed_compounds=r["scored"],
                rho=r["rho"],
                tau_b=r["tau_b"],
                correct_3x=r["correct"],
                pairs_3x=r["pairs_planned"],
            )
        )
        key = (r["assay"], r["receptor"])
        target_counts[(r["target"], arm)][key] = int(r["correct"]) / int(
            r["pairs_planned"]
        )
    assert len(assays) == 36
    targets = sorted({r["target"] for r in assays})
    macro = []
    for a in ROLES:
        av = {
            t: sum(target_counts[t, a].values()) / len(target_counts[t, a])
            for t in targets
        }
        macro.append(dict(arm=a, **av, target_equal_mean=sum(av.values()) / len(av)))
    out = {
        "builds.json": json.dumps(dict(versions=versions), indent=2) + "\n",
        "assays.csv": table(assays),
        "affinity_equal_target.csv": table(macro),
        "matched_cost.csv": table(matched_cost()),
    }
    # Include every prespecified seed and direction in the scheduled denominator.
    for t in ("BCL2L1", "DPP4", "NUDT1"):
        observed = read(HERE / "external" / t / "summary.csv")
        by = {(r["arm"], r["cohort"]): r for r in observed if r["target"] == "ALL"}
        planned = []
        for arm in ROLES:
            for cohort in ("cognate", "reciprocal"):
                r = by.get((arm, cohort))
                if r is None:
                    r = dict.fromkeys(observed[0], "")
                    r.update(
                        arm=arm,
                        cohort=cohort,
                        target="ALL",
                        scheduled="0",
                        valid="0",
                        empty="0",
                        failed="0",
                    )
                executed = int(r["scheduled"])
                planned.append(
                    dict(
                        r,
                        scheduled="16",
                        execution_planned_after_preparation=executed,
                        excluded_before_docking=16 - executed,
                    )
                )
        out["planned_" + t + ".csv"] = table(planned)
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    for name, contents in render().items():
        path = HERE / name
        if args.write:
            path.write_text(contents)
        else:
            assert path.read_text() == contents, name
