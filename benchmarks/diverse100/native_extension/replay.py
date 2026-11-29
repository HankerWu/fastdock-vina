"""Derive extension tables from native receipts and original coordinates."""

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
sys.path.insert(0, str(BENCH))
sys.path.insert(0, str(BENCH.parent / "receptor_linkage/aurora"))
from evaluate_poses import evaluate_row
from overview import MEASURES, intervals, weighted
from pose_probe import mapped_rmsd
from run import rows
from verify_panel import verify


def write(rows_, path):
    pd.DataFrame(rows_).to_csv(
        path, index=False, compression={"method": "gzip", "mtime": 0}
    )


def contrast(candidate, baseline, comparison):
    fields = ["target", "task_id"]
    a = candidate.set_index(fields)[MEASURES]
    b = baseline.set_index(fields)[MEASURES]
    shared = a.index.intersection(b.index)
    delta = a.loc[shared] - b.loc[shared]
    for metric in MEASURES:
        valid = delta[metric].dropna()
        targets = valid.groupby(level="target").mean()
        lo, hi = intervals(targets.to_numpy())
        yield dict(
            **comparison,
            metric=metric,
            paired_receipts=len(shared),
            valid_pairs=len(valid),
            targets=len(targets),
            mean_delta=targets.mean(),
            lo95=lo,
            hi95=hi,
        )


def distributions(frame):
    # Discrete inverse weighted ECDF. Work only with poses where RMSD exists.
    for (seed, engine), sample in frame.groupby(["seed", "engine"]):
        valid = sample.loc[sample.top1_A.notna()].copy()
        if valid.empty:
            continue
        targets = valid.groupby(["family", "target"]).task_id.transform("size")
        families = valid.groupby("family").target.transform("nunique")
        for label, weights in [
            ("sample", np.ones(len(valid))),
            ("target", 1.0 / targets),
            ("category", 1.0 / (targets * families)),
        ]:
            for metric in ("top1_A", "best3_A", "best5_A", "oracle_A"):
                order = np.argsort(valid[metric].to_numpy(), kind="stable")
                x = valid[metric].to_numpy()[order]
                w = np.asarray(weights)[order].cumsum()
                for q in (0.1, 0.25, 0.5, 0.75, 0.9):
                    yield dict(
                        seed=seed,
                        engine=engine,
                        weighting=label,
                        valid=len(valid),
                        metric=metric,
                        quantile=q,
                        rmsd_A=x[np.searchsorted(w, w[-1] * q)],
                    )


def equal_k(native, nominal):
    def pool_map(frame):
        return {
            (s, e, t): g.sort_values("rank").rmsd_A.to_numpy()
            for (s, e, t), g in frame.groupby(["seed", "engine", "task_id"])
        }

    old, new = pool_map(nominal), pool_map(native)
    for (s, e, t), x in sorted(new.items()):
        if (s, e, t) not in old:
            continue
        y = old[s, e, t]
        k = min(len(x), len(y))
        yield dict(
            seed=s,
            engine=e,
            task_id=t,
            native_modes=len(x),
            nominal_modes=len(y),
            common_k=k,
            native_best_A=x[:k].min(),
            nominal_best_A=y[:k].min(),
            native_minus_nominal_A=x[:k].min() - y[:k].min(),
        )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("jobs", "data", "output"):
        p.add_argument(name, type=Path)
    a = p.parse_args()
    a.output.mkdir(parents=True, exist_ok=True)
    verified = verify(
        a.jobs, a.data, None, BENCH / "panel/lock.json", BENCH / "panel/tasks.csv"
    )
    tasks = {r["task_id"]: r for r in rows(BENCH / "panel/tasks.csv")}
    records = [
        json.loads(p.read_bytes()) for p in sorted(a.jobs.glob("jobs/*/*/receipt.json"))
    ]
    by_key = {(r["engine"], r["task_id"], r["seed"]): r for r in records}
    if len(records) != len(by_key) or any(r["regime"] != "native" for r in records):
        raise ValueError("Supply the native-only cache")
    plans = {
        (e, t, s)
        for p in a.jobs.glob("plan-*.json")
        for t, e, s, g, _ in json.loads(p.read_bytes())
        if g == "native"
    }
    if len(plans) != 3542 or len(by_key) != verified["executed"]:
        raise ValueError("Incomplete schedule or receipt identity")
    inventory, cells, ranks = [], [], []
    certs = {
        r["key"]: r
        for r in rows(BENCH / "upstream_counters_native/certification.csv")
        if r["status"] == "certified"
    }
    for engine, task_id, seed in sorted(plans):
        rec = by_key.get((engine, task_id, seed))
        t = tasks[task_id]
        inventory.append(
            dict(
                seed=seed,
                engine=engine,
                task_id=task_id,
                target=t["target"],
                family=t["family"],
                task_type=t["task_type"],
                status=rec["status"] if rec else "pending",
                job_key=rec["key"] if rec else None,
            )
        )
        if rec:
            cell, modes = evaluate_row(rec, t, a.data, a.jobs, mapped_rmsd)
            cell["counter_source"] = (
                "native" if cell["hunt_evals"] is not None else "unavailable"
            )
            cert = certs.get(rec["key"])
            if cert:
                if (
                    cert["stock_pose_sha256"] != rec["pose_sha256"]
                    or cert["stock_elf_sha256"] != rec["elf_sha256"]
                ):
                    raise ValueError(
                        "Stock coordinate or binary mismatch for certified upstream counts"
                    )
                for field in ("hunt_evals", "second_evals", "explicit_evals"):
                    cell[field] = int(cert[field])
                cell["counter_source"] = "upstream_counters_native/certification.csv"
            cells.append(cell)
            ranks.extend(modes)
    write(inventory, a.output / "inventory.csv.gz")
    write(cells, a.output / "cells.csv.gz")
    write(ranks, a.output / "ranks.csv.gz")
    frame = pd.DataFrame(cells)
    engines = sorted({key[0] for key in plans})
    nominal = pd.read_csv(BENCH / "structural/results/cells.csv.gz").query(
        "regime == 'nominal'"
    )
    summaries, paired, fronts = [], [], []
    for seed, panel in frame.groupby("seed"):
        sets = [set(panel[panel.engine == e].task_id) for e in engines]
        common = set.intersection(*sets)
        support = panel[panel.task_id.isin(common)]
        for e, sample in panel.groupby("engine"):
            other = nominal[(nominal.engine == e) & (nominal.seed == seed)]
            paired.extend(
                contrast(
                    sample,
                    other,
                    dict(
                        seed=seed,
                        comparison="native_minus_nominal",
                        candidate=e,
                        baseline=e,
                    ),
                )
            )
            for base in dict.fromkeys(
                [
                    "official",
                    "parent",
                    "stable",
                    {"blind": "de", "scout": "blind", "bfgs": "bfgs_pre"}.get(e),
                ]
            ):
                if base and base != e:
                    paired.extend(
                        contrast(
                            sample,
                            panel[panel.engine == base],
                            dict(
                                seed=seed,
                                comparison="native_between_profiles",
                                candidate=e,
                                baseline=base,
                            ),
                        )
                    )
            if seed != 410017:
                other = frame[(frame.engine == e) & (frame.seed == 410017)]
                paired.extend(
                    contrast(
                        sample,
                        other,
                        dict(
                            seed=seed,
                            comparison="native_seed_minus_primary",
                            candidate=e,
                            baseline=e,
                        ),
                    )
                )
        for label, part in [("observed", panel), ("all_11_complete", support)]:
            for e, sample in part.groupby("engine"):
                for row in weighted(sample):
                    summaries.append(
                        dict(
                            seed=seed,
                            support=label,
                            engine=e,
                            failures=int((sample.status != "ok").sum()),
                            **row,
                        )
                    )
        if len(common) and support.status.eq("ok").all():
            matched = nominal[(nominal.seed == seed) & nominal.task_id.isin(common)]
            if len(matched) != len(support) or not matched.status.eq("ok").all():
                raise ValueError(
                    "Missing nominal counterpart on paired frontier support"
                )
            both = pd.concat([matched, support])
            m = (
                both.groupby(["regime", "engine", "target"])[["top1_A", "cpu_s"]]
                .mean()
                .groupby(level=[0, 1])
                .mean()
            )
            for (budget, e), row in m.iterrows():
                dominates = m[(m <= row).all(axis=1) & (m < row).any(axis=1)]
                fronts.append(
                    dict(
                        seed=seed,
                        regime=budget,
                        engine=e,
                        tasks=len(common),
                        targets=support.target.nunique(),
                        top1_A=row.top1_A,
                        cpu_s=row.cpu_s,
                        nondominated=int(dominates.empty),
                        dominated_by="|".join(
                            "/".join(index) for index in dominates.index
                        ),
                    )
                )
    write(summaries, a.output / "summary.csv.gz")
    write(paired, a.output / "paired.csv.gz")
    write(fronts, a.output / "frontier.csv.gz")
    write(distributions(frame), a.output / "quantiles.csv.gz")
    nominal_ranks = pd.read_csv(BENCH / "structural/results/ranks.csv.gz").query(
        "regime == 'nominal'"
    )
    write(equal_k(pd.DataFrame(ranks), nominal_ranks), a.output / "common_k.csv.gz")
    print(json.dumps(verified, indent=2))


if __name__ == "__main__":
    main()
