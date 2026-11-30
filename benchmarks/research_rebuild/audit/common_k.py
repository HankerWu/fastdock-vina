"""Matched four-pool K sensitivity for the retrospective DE versus official budget reversal."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def compute(native, previous, tasks, out):
    both = pd.concat([previous[previous.regime.eq("nominal")], native], ignore_index=True)
    both = both[both.engine.isin(["de", "official"])]
    cells = []
    for (seed, task), group in both.groupby(["seed", "task_id"]):
        pools = {k: g.sort_values("rank").rmsd_A.to_numpy() for k, g in group.groupby(["regime","engine"])}
        if len(pools) != 4:
            continue
        k = min(map(len, pools.values()))
        def delta(regime):
            return pools[regime,"de"][:k].min() - pools[regime,"official"][:k].min()
        cells.append(dict(seed=seed, task=task, target=tasks.at[task,"target"], k=k,
                          nominal_oracle_delta=delta("nominal"), native_oracle_delta=delta("native")))
    data = pd.DataFrame(cells)
    data["interaction"] = data.native_oracle_delta - data.nominal_oracle_delta
    data.to_csv(out / "common_k_cells.csv", float_format="%.9g", index=False)
    summary = []
    for seed, group in data.groupby("seed"):
        means = group.groupby("target")[["nominal_oracle_delta","native_oracle_delta","interaction"]].mean()
        rng = np.random.default_rng(20261130)
        samples = rng.integers(len(means), size=(2000, len(means)))
        lo, hi = np.quantile(means.interaction.to_numpy()[samples].mean(axis=1), [.025,.975])
        summary.append(dict(seed=seed, tasks=len(group), targets=len(means), min_k=group.k.min(),
                            median_k=group.k.median(), max_k=group.k.max(), **means.mean().to_dict(),
                            change_lo95=lo, change_hi95=hi))
    pd.DataFrame(summary).to_csv(out / "common_k_summary.csv", float_format="%.9g", index=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path, help="benchmarks/diverse100")
    parser.add_argument("merge", type=Path, help="restored native science tables")
    parser.add_argument("out", type=Path)
    a = parser.parse_args()
    native = pd.read_csv(a.merge / "ranks.csv.gz")
    inventory = pd.read_csv(a.merge / "inventory.csv.gz")
    selected = inventory.loc[inventory.status.eq("ok"), "primary_attempt"]
    n = native[native.attempt.isin(selected)]
    previous = pd.read_csv(a.base / "structural/results/ranks.csv.gz")
    tasks = pd.read_csv(a.base / "panel/tasks.csv").set_index("task_id")
    compute(n, previous, tasks, a.out)


if __name__ == "__main__":
    main()
