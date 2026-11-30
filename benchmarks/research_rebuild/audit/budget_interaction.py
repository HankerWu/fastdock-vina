"""Test how a within-task engine contrast changes between the two registered budgets."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def analyze(cells):
    metrics = ("top1_A", "oracle_A", "regret_A", "best5_A")
    contrasts = [("stable", "official"), ("de", "official"), ("de", "stable"),
                 ("bfgs", "bfgs_pre"), ("blind", "de"), ("scout", "official")]
    tables = []
    for seed, records in cells.groupby("seed"):
        valid = records[records.status.eq("ok")]
        grouping = ["target", "task_id"]
        common = valid.groupby(grouping).size().loc[lambda v: v.eq(22)].index
        for metric in metrics:
            wide = valid.pivot(index=grouping, columns=["regime", "engine"], values=metric)
            for engine, baseline in contrasts:
                lo = wide[("nominal", engine)] - wide[("nominal", baseline)]
                hi = wide[("native", engine)] - wide[("native", baseline)]
                both = pd.DataFrame({"nominal_delta": lo, "native_delta": hi}).dropna()
                for label, frame in [("both_profiles", both), ("all_11", both.loc[common])]:
                    if frame.empty:
                        continue
                    t = frame.groupby(level="target").mean()
                    interaction = t.native_delta - t.nominal_delta
                    rng = np.random.default_rng(20261130)
                    draws = rng.integers(len(t), size=(2000, len(t)))
                    interval = np.quantile(interaction.to_numpy()[draws].mean(axis=1), [.025,.975])
                    tables.append(dict(seed=seed, support=label, engine=engine, baseline=baseline,
                                       metric=metric, tasks=len(frame), targets=len(t),
                                       nominal_delta=t.nominal_delta.mean(), native_delta=t.native_delta.mean(),
                                       change=interaction.mean(), change_lo95=interval[0], change_hi95=interval[1]))
    return pd.DataFrame(tables)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cells", type=Path)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    analyze(pd.read_csv(a.cells)).to_csv(a.out, float_format="%.9g", index=False)
