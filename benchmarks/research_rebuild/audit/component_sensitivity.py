"""Resample entire pre-existing sequence, domain, pocket and scaffold components."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def estimate(t, owners, draw_counts):
    groups = t.groupby(t.index.map(owners))
    total = groups.sum().to_numpy()
    count = groups.size().to_numpy()
    n = len(count)
    value = total.sum() / count.sum()
    if n < 2:
        return dict(targets=len(t), components=n, effect=value)
    boot = draw_counts(n)
    replicates = (boot@total) / (boot@count)
    excluded = (total.sum()-total) / (count.sum()-count)
    lo, hi = np.quantile(replicates,[.025,.975])
    return dict(targets=len(t), components=n, max_component_size=int(max(count)), effect=value,
                component_lo95=lo, component_hi95=hi, omit_largest=excluded[np.argmax(count)],
                leave_one_min=min(excluded), leave_one_max=max(excluded))


def compute(table, d, candidate=False):
    sys.path.insert(0,str(d))
    from secondary_structure import block_counts
    owners = {t:i for i,g in enumerate(json.loads((d/"release/split_components.json").read_text())) for t in g}
    if not table.target.isin(owners).all():
        raise ValueError("A frozen structural component is missing")
    pairs = [("halton","official"),("halton","stable"),("halton","iid")] if candidate else [
        ("de","official"),("stable","official"),("bfgs","bfgs_pre"),("blind","de"),("scout","official")]
    success = table[table.status.eq("ok")]
    out = []
    for seed, data in success.groupby("seed"):
        for metric in ("top1_A","oracle_A","regret_A"):
            w = data.pivot(index=["target","task_id"],columns=["regime","engine"],values=metric)
            for arm, base in pairs:
                nominal = w["nominal",arm] - w["nominal",base]
                if candidate:
                    all_effects = {"nominal":nominal.dropna()}
                else:
                    native = w["native",arm] - w["native",base]
                    intersection = pd.DataFrame({"nominal":nominal,"native":native}).dropna()
                    all_effects = {"native":intersection.native,"same_tasks_nominal":intersection.nominal,
                                   "change_native_minus_nominal":intersection.native-intersection.nominal}
                for endpoint, differences in all_effects.items():
                    target = differences.groupby(level="target").mean()
                    if len(target):
                        out.append(dict(seed=seed, metric=metric, contrast=endpoint, engine=arm, comparator=base,
                                        valid_tasks=len(differences), **estimate(target,owners,block_counts)))
    return pd.DataFrame(out)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path); p.add_argument("output",type=Path)
    a=p.parse_args()
    bench=a.repo.resolve()/"benchmarks"
    d=bench/"diverse100"
    tasks = set(pd.read_csv(d/"panel/tasks.csv").task_id)
    fresh=pd.read_csv(bench/"research_rebuild/native/results/cells.csv.gz")
    fresh=fresh[(fresh.regime=="nominal") & (fresh.seed==410017) &
                fresh.task_id.isin(tasks) & fresh.engine.isin(["iid","halton"])]
    old=pd.read_csv(d/"structural/results/cells.csv.gz")
    old=old[(old.regime=="nominal")&(old.seed==410017)&old.engine.isin(["official","stable"])]
    compute(pd.concat([fresh,old]),d,candidate=True).to_csv(a.output,float_format="%.9g",index=False)
