"""Aggregate the frozen primary seed across task types and biochemical properties."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

PRIMARY = 410017
MEASURES = [
    "top1_A",
    "best3_A",
    "best5_A",
    "oracle_A",
    "regret_A",
    "top1_hit",
    "pool_hit",
    "severe_top1",
    "hard_clash_top1",
    "cpu_s",
    "wall_s",
    "peak_rss_kib",
]
CONTROLS = [
    ("bfgs", "bfgs_pre"),
    ("smooth", "smooth_off"),
    ("de", "stable"),
    ("blind", "de"),
    ("scout", "blind"),
]


def weighted(frame):
    target = frame.groupby(["family", "target"])[MEASURES].mean()
    for name, values in [
        ("sample", frame[MEASURES]),
        ("target", target),
        ("category", target.groupby(level=0).mean()),
    ]:
        yield dict(
            weighting=name,
            cells=len(frame),
            valid=int(frame.top1_A.count()),
            targets=len(target),
            categories=frame.family.nunique(),
            **values.mean().to_dict(),
        )


def intervals(values):
    if len(values) < 2:
        return np.nan, np.nan
    rng = np.random.default_rng(20261129)
    return np.quantile(
        values[rng.integers(0, len(values), (2000, len(values)))].mean(axis=1),
        [0.025, 0.975],
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for n in ("cells", "tasks", "complexes", "output"):
        p.add_argument(n, type=Path)
    a = p.parse_args()
    a.output.mkdir(exist_ok=True, parents=True)
    table = pd.read_csv(a.cells)
    # Avoid overweighting the repeat subpanel.
    table = table[table.seed == PRIMARY].copy()
    tasks = pd.read_csv(a.tasks).set_index("task_id")
    prop = pd.read_csv(a.complexes).set_index(["target", "pdb"])

    density = (
        pd.read_csv(Path(__file__).with_name("deposit_validation.csv"))
        .set_index(["target", "pdb"])
        .rscc
    )

    def props(r):
        task = tasks.loc[r.task_id]
        lig = prop.loc[r.target, task.ligand_pdb]
        rscc = density.loc[r.target, task.ligand_pdb]
        apo = task.task_type == "apo_holo"
        rec = None if apo else prop.loc[r.target, task.receiver_pdb]
        return pd.Series(
            dict(
                source_density="not reported"
                if pd.isna(rscc)
                else "<0.80"
                if rscc < 0.80
                else ">=0.80",
                ligand_flex="0-4"
                if lig.rotors < 5
                else "5-9"
                if lig.rotors < 10
                else "10+",
                ligand_size="<25"
                if lig.heavy_atoms < 25
                else "25-34"
                if lig.heavy_atoms < 35
                else "35+",
                ligand_charge="negative"
                if lig.charge < 0
                else "positive"
                if lig.charge > 0
                else "neutral",
                receiver_metal="unassigned apo"
                if apo
                else "present"
                if pd.notna(rec.metals)
                else "absent",
                receiver_water="unassigned apo"
                if apo
                else "near native ligand"
                if rec.waters_within_3p5 > 0
                else "none within 3.5 A",
                receiver_hydrophobic="unassigned apo"
                if apo
                else ">=0.5"
                if rec.hydrophobic_contact_fraction >= 0.5
                else "<0.5",
                receiver_openness="unassigned apo"
                if apo
                else "one or more open rays"
                if rec.open_rays_fraction > 0
                else "no open ray",
            )
        )

    first = table.drop_duplicates("task_id").set_index("task_id", drop=False)
    properties = first.apply(props, axis=1)
    table = table.join(properties, on="task_id")
    summary = []
    paired = []
    front = []
    for regime, subset in table.groupby("regime"):
        for field in ["all", "split", "task_type", "family", *properties.columns]:
            groups = [("all", subset)] if field == "all" else subset.groupby(field)
            for label, group in groups:
                for e, rr in group.groupby("engine"):
                    for row in weighted(rr):
                        summary.append(
                            dict(
                                regime=regime, field=field, group=label, engine=e, **row
                            )
                        )
                # Equal-target paired differences only, on common actually measured supports.
                engines = set(group.engine)
                comparisons = set(CONTROLS) | {
                    (e, b)
                    for e in engines
                    for b in ("official", "parent", "stable")
                    if e != b
                }
                sub = {
                    e: rr.set_index(["task_id", "seed", "target"])
                    for e, rr in group.groupby("engine")
                }
                for e, b in sorted(comparisons):
                    if e not in sub or b not in sub:
                        continue
                    diff = sub[e][MEASURES] - sub[b][MEASURES]
                    for metric in (
                        "top1_A",
                        "oracle_A",
                        "top1_hit",
                        "pool_hit",
                        "cpu_s",
                    ):
                        d = diff[metric].dropna()
                        t = d.groupby(level="target").mean()
                        if t.empty:
                            continue
                        lo, hi = intervals(t.to_numpy())
                        paired.append(
                            dict(
                                regime=regime,
                                field=field,
                                group=label,
                                engine=e,
                                baseline=b,
                                metric=metric,
                                cells=len(d),
                                targets=len(t),
                                mean_delta=t.mean(),
                                lo95=lo,
                                hi95=hi,
                                lower_targets=sum(t < 0),
                                equal_targets=sum(t == 0),
                                higher_targets=sum(t > 0),
                            )
                        )
        support = [set(zip(f.task_id, f.seed)) for _, f in subset.groupby("engine")]
        if any(s != support[0] for s in support) or subset.top1_A.isna().any():
            continue
        m = (
            subset.groupby(["engine", "target"])[["cpu_s", "top1_A"]]
            .mean()
            .groupby(level=0)
            .mean()
        )
        for e, r in m.iterrows():
            dominates = m[
                (m.cpu_s <= r.cpu_s)
                & (m.top1_A <= r.top1_A)
                & ((m.cpu_s < r.cpu_s) | (m.top1_A < r.top1_A))
            ]
            front.append(
                dict(
                    regime=regime,
                    engine=e,
                    targets=subset.target.nunique(),
                    cells=len(support[0]),
                    target_equal_top1_A=r.top1_A,
                    target_equal_cpu_s=r.cpu_s,
                    nondominated=int(dominates.empty),
                    dominated_by="|".join(dominates.index),
                )
            )
    for name, items in (
        ("overview", summary),
        ("contrasts", paired),
        ("frontier", front),
    ):
        pd.DataFrame(items).to_csv(
            a.output / (name + ".csv.gz"),
            index=False,
            compression={"method": "gzip", "mtime": 0},
        )


if __name__ == "__main__":
    main()
