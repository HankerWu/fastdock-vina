"""Describe matched budget changes and performance across frozen receptor displacements."""

import argparse
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
from audit_structure import (
    BASELINES,
    CONTROLS,
    block_counts,
    mean,
    number,
    resolve,
    rows,
)
from evaluate_poses import write

METRICS = (
    "top1_A",
    "oracle_A",
    "regret_A",
    "top1_hit",
    "pool_hit",
    "severe_top1",
    "cpu_s",
)
PRIMARY = 410017
REPEAT = 410029


def reduced(records, field):
    values = defaultdict(list)
    for r in records:
        v = r[field]
        if np.isfinite(v):
            values[r["target"]].append(v)
    a = np.array([mean(values[t]) for t in sorted(values)])
    mid = mean(a)
    if len(a) < 2:
        return mid, None, None
    lo, hi = np.percentile(block_counts(len(a)) @ a / len(a), [2.5, 97.5])
    return mid, lo, hi


def paired_summary(new, control):
    common_keys = sorted(new.keys() & control.keys())
    out = {"pairs": len(common_keys)}
    delta = []
    for k in common_keys:
        a, b = new[k], control[k]
        if a["target"] != b["target"]:
            raise ValueError(f"Identity mismatch at {k}")
        delta.append(dict(target=a["target"], **{f: a[f] - b[f] for f in METRICS}))
    out["targets"] = len({r["target"] for r in delta})
    for f in METRICS:
        value, lo, hi = reduced(delta, f)
        out[f + "_delta"] = value
        out[f + "_delta_lo95"] = lo
        out[f + "_delta_hi95"] = hi
        out[f + "_new"] = reduced([new[k] for k in common_keys], f)[0]
        out[f + "_control"] = reduced([control[k] for k in common_keys], f)[0]
    out["cpu_ratio_of_means"] = (
        out["cpu_s_new"] / out["cpu_s_control"] if out["cpu_s_control"] else None
    )
    out["top1_win_tie_loss"] = "|".join(
        str(sum(f(r["top1_A"]) for r in delta))
        for f in (lambda a: a < 0, lambda a: a == 0, lambda a: a > 0)
    )
    return out


def displacement_metadata(bench, tasks):
    cross = json.loads((bench / "release/alignments.json").read_bytes())
    apo = {
        f"{r['target']}_{r['query']}_apo_{r['receiver']}": r
        for r in json.loads((bench / "panel/admitted.json").read_bytes())
    }
    bins = {}
    for t, v in tasks.items():
        kind = v["task_type"]
        d = 0.0
        if kind == "cognate":
            label = "identical crystal frame"
        else:
            d = float(
                cross[t]["c_alpha_rmsd"] if kind == "cross" else apo[t]["pocket_rmsd"]
            )
            label = "<0.5" if d < 0.5 else "0.5 to <1.0" if d < 1 else ">=1.0"
        bins[t] = kind, d, label
    return bins


def dependency_sensitivity(bench, arms):
    """Resample complete frozen family/pocket/scaffold-connected components."""
    components = json.loads((bench / "release/split_components.json").read_bytes())
    owner = {t: i for i, component in enumerate(components) for t in component}
    engines = {e for e, reg, seed in arms if reg == "nominal" and seed == PRIMARY}
    pairs = sorted(
        set(CONTROLS) | {(e, b) for e in engines for b in BASELINES if e != b}
    )
    results = []
    for e, b in pairs:
        new = arms.get((e, "nominal", PRIMARY), {})
        control = arms.get((b, "nominal", PRIMARY), {})
        split_names = sorted({r["split"] for r in new.values()})
        for split in ["all", *split_names]:
            by_target = defaultdict(list)
            for t in sorted(new.keys() & control.keys()):
                if split != "all" and new[t]["split"] != split:
                    continue
                diff = new[t]["top1_A"] - control[t]["top1_A"]
                if np.isfinite(diff):
                    by_target[new[t]["target"]].append(diff)
            if not by_target:
                continue
            clusters = defaultdict(list)
            for target, values in by_target.items():
                clusters[owner[target]].append(mean(values))
            groups = [clusters[k] for k in sorted(clusters)]
            n = len(groups)
            cluster_sums = np.array([sum(g) for g in groups])
            cluster_sizes = np.array([len(g) for g in groups])
            total = float(cluster_sums.sum() / cluster_sizes.sum())
            out = {
                "engine": e,
                "baseline": b,
                "split": split,
                "valid_tasks": sum(map(len, by_target.values())),
                "targets": len(by_target),
                "dependency_components": n,
                "largest_observed_component_targets": int(max(cluster_sizes)),
                "top1_target_equal_delta_A": total,
            }
            if n > 1:
                # Keep the target-equal estimand. Each draw contains whole
                # clusters; the number of targets following a draw can vary.
                counts = block_counts(n)
                boot = (counts @ cluster_sums) / (counts @ cluster_sizes)
                lo, hi = np.percentile(boot, [2.5, 97.5])
                leave_one = (sum(cluster_sums) - cluster_sums) / (
                    sum(cluster_sizes) - cluster_sizes
                )
                out.update(
                    component_bootstrap_lo95_A=lo,
                    component_bootstrap_hi95_A=hi,
                    leave_one_component_out_min_A=min(leave_one),
                    leave_one_component_out_max_A=max(leave_one),
                )
            results.append(out)
    return results


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("bench", "tables", "out"):
        p.add_argument(name, type=Path)
    a = p.parse_args()
    a.out.mkdir(exist_ok=True, parents=True)
    tasks = {r["task_id"]: r for r in rows(a.bench / "panel/tasks.csv")}
    meta = displacement_metadata(a.bench, tasks)
    arms = defaultdict(dict)
    strata = defaultdict(dict)
    for r in rows(resolve(a.tables / "cells.csv")):
        task = r["task_id"]
        for f in METRICS:
            r[f] = number(r[f])
        data = arms[(r["engine"], r["regime"], int(r["seed"]))]
        if task in data:
            raise ValueError(f"Duplicate attempt for {task}")
        data[task] = r
        if r["regime"] == "nominal" and int(r["seed"]) == PRIMARY:
            kind, _d, label = meta[task]
            strata[(kind, label, r["engine"])][task] = r
    summaries = []
    for engine in sorted({e for e, _, _ in arms}):
        base = arms[(engine, "nominal", PRIMARY)]
        for change, reg, seed in (
            ("native minus nominal, same seed", "native", PRIMARY),
            ("repeat minus primary, same budget", "nominal", REPEAT),
        ):
            new = arms[(engine, reg, seed)]
            if new and base:
                summaries.append(
                    dict(engine=engine, contrast=change, **paired_summary(new, base))
                )
    write(a.out / "budget_seed_pairs.csv", summaries)
    strata_results = []
    for (kind, label, engine), new in sorted(strata.items()):
        for baseline in BASELINES:
            control = strata.get((kind, label, baseline), {})
            common = new.keys() & control.keys()
            if engine == baseline or not common:
                continue
            ds = [meta[t][1] for t in common]
            strata_results.append(
                dict(
                    task_type=kind,
                    pocket_CA_RMSD_A=label,
                    min_CA_A=min(ds),
                    max_CA_A=max(ds),
                    engine=engine,
                    baseline=baseline,
                    **paired_summary(new, control),
                )
            )
    write(a.out / "receptor_change_strata.csv", strata_results)
    write(a.out / "dependency_sensitivity.csv", dependency_sensitivity(a.bench, arms))


if __name__ == "__main__":
    main()
