"""Derive extension tables from native receipts and original coordinates."""

import argparse
import json
import os
import subprocess
import sys
import tempfile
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
from reproduce_results import raw as table_bytes
from run import THREAD_ENV, rows, sha
from verify_panel import verify
from verify_upstream_counts import verify as verify_counts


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


def budget_effects(native, nominal, old_tasks):
    # Keep identical tasks and seed in all four arms before comparing the two budgets.
    for seed, samples in native.groupby("seed"):
        matched = pd.concat([samples, nominal[nominal.seed == seed]])
        for candidate, base in [
            ("stable", "official"),
            ("de", "stable"),
            ("blind", "de"),
            ("scout", "blind"),
            ("bfgs", "bfgs_pre"),
        ]:
            pair = matched[matched.engine.isin([candidate, base])]
            for metric in ("top1_A", "oracle_A", "cpu_s"):
                matrix = pair.pivot(
                    index=["target", "task_id"],
                    columns=["regime", "engine"],
                    values=metric,
                )
                cols = [
                    (b, e) for b in ("native", "nominal") for e in (candidate, base)
                ]
                complete = matrix.reindex(
                    columns=pd.MultiIndex.from_tuples(cols)
                ).dropna()
                initial = complete.index.get_level_values("task_id").isin(old_tasks)
                for label, subset in [
                    ("all_paired", complete),
                    ("original_12", complete[initial]),
                    ("other_298", complete[~initial]),
                ]:
                    if subset.empty:
                        continue
                    t = subset.groupby(level="target").mean()
                    nd = t["native", candidate] - t["native", base]
                    od = t["nominal", candidate] - t["nominal", base]
                    dn_lo, dn_hi = intervals(nd.to_numpy())
                    lo, hi = intervals((nd - od).to_numpy())
                    row = dict(
                        seed=seed,
                        candidate=candidate,
                        baseline=base,
                        metric=metric,
                        support=label,
                        paired_tasks=len(subset),
                        targets=len(t),
                        native_delta=nd.mean(),
                        native_lo95=dn_lo,
                        native_hi95=dn_hi,
                        nominal_delta=od.mean(),
                        native_minus_nominal_delta=(nd - od).mean(),
                        interaction_lo95=lo,
                        interaction_hi95=hi,
                    )
                    if metric == "cpu_s":
                        cpu = t["native"].to_numpy()
                        row["native_ratio_of_target_means"] = (
                            cpu[:, 0].mean() / cpu[:, 1].mean()
                        )
                        if len(t) > 1:
                            rng = np.random.default_rng(20261129)
                            sampled = cpu[rng.integers(0, len(t), (2000, len(t)))].mean(
                                axis=1
                            )
                            row["ratio_lo95"], row["ratio_hi95"] = np.quantile(
                                sampled[:, 0] / sampled[:, 1], [0.025, 0.975]
                            )
                    yield row


def seed_budget_effects(native, nominal):
    # Restrict to the same tasks in both seed pairs; second-seed publication is partial.
    for engine, pair in pd.concat([native, nominal]).groupby("engine"):
        for metric in MEASURES:
            matrix = pair.pivot(
                index=["target", "task_id"], columns=["seed", "regime"], values=metric
            )
            cols = [(s, b) for s in (410017, 410029) for b in ("native", "nominal")]
            complete = matrix.reindex(columns=pd.MultiIndex.from_tuples(cols)).dropna()
            if complete.empty:
                continue
            targets = complete.groupby(level="target").mean()
            first = targets[410017, "native"] - targets[410017, "nominal"]
            second = targets[410029, "native"] - targets[410029, "nominal"]
            lo, hi = intervals((second - first).to_numpy())
            yield dict(
                engine=engine,
                metric=metric,
                paired_tasks=len(complete),
                targets=len(targets),
                primary_nominal=targets[410017, "nominal"].mean(),
                primary_native=targets[410017, "native"].mean(),
                repeat_nominal=targets[410029, "nominal"].mean(),
                repeat_native=targets[410029, "native"].mean(),
                primary_change=first.mean(),
                repeat_change=second.mean(),
                change_diff=second.mean() - first.mean(),
                lo95=lo,
                hi95=hi,
            )


def matched_summary(native, nominal):
    # Estimate each regime on exactly the attempted native support, retaining failed attempts.
    for (seed, engine), sample in native.groupby(["seed", "engine"]):
        old = nominal[
            (nominal.seed == seed)
            & (nominal.engine == engine)
            & nominal.task_id.isin(sample.task_id)
        ]
        if len(old) != len(sample) or set(old.task_id) != set(sample.task_id):
            raise ValueError("Missing or duplicated nominal counterpart")
        for budget, g in [("nominal", old), ("native", sample)]:
            for group, sub in [("all", g), *g.groupby("family")]:
                for row in weighted(sub):
                    yield dict(
                        seed=seed, engine=engine, budget=budget, category=group, **row
                    )


def replay_native(rec, task, data, bins):
    if rec["status"] != "ok":
        raise ValueError(
            "Selected verification key has no original successful native pose"
        )
    binary = Path(json.loads(bins.read_text())[rec["engine"]]).resolve()
    if sha(binary) != rec["elf_sha256"]:
        raise ValueError("Executable differs from selected receipt")
    with tempfile.TemporaryDirectory() as tmp:
        pose = Path(tmp) / "pose.pdbqt"
        cmd = [
            str(binary),
            "--receptor",
            str((data / task["receptor"]).resolve()),
            "--ligand",
            str((data / task["ligand"]).resolve()),
            "--out",
            str(pose),
            *rec["options"],
        ]
        subprocess.run(
            cmd,
            cwd=tmp,
            stdout=subprocess.DEVNULL,
            check=True,
            timeout=rec["timeout_s"],
            env=dict(os.environ, **THREAD_ENV),
        )
        if sha(pose) != rec["pose_sha256"]:
            raise ValueError("Re-executed native pose differs")
        print(
            f"Native replay {rec['key']} reproduced {rec['published_n']} modes: {sha(pose)}",
            flush=True,
        )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("jobs", "data", "output"):
        p.add_argument(name, type=Path)
    p.add_argument(
        "--native-key",
        help="Re-execute the exact native receipt and compare its pool SHA-256",
    )
    p.add_argument("--bins", type=Path, help="JSON executable map for --native-key")
    p.add_argument(
        "--verify",
        action="store_true",
        help="Compare regenerated tables with the published checkpoint",
    )
    a = p.parse_args()
    if a.verify and a.output.resolve() == (HERE / "results").resolve():
        p.error("Recompute in a separate output directory before verification")
    if bool(a.native_key) != bool(a.bins):
        p.error("Use --native-key and --bins together")
    a.output.mkdir(parents=True, exist_ok=True)
    verified = verify(
        a.jobs, a.data, None, BENCH / "panel/lock.json", BENCH / "panel/tasks.csv"
    )
    tasks = {r["task_id"]: r for r in rows(BENCH / "panel/tasks.csv")}
    records = [
        json.loads(p.read_bytes()) for p in sorted(a.jobs.glob("jobs/*/*/receipt.json"))
    ]
    if a.native_key:
        requested = [r for r in records if r["key"] == a.native_key]
        if len(requested) != 1:
            raise ValueError("Requested native receipt is absent or duplicated")
        rec = requested[0]
        replay_native(rec, tasks[rec["task_id"]], a.data, a.bins)
        verified["replayed_profiles"] = [rec["engine"]]
        verified["native_receipt_replay"] = {
            field: rec[field]
            for field in (
                "key",
                "engine",
                "task_id",
                "seed",
                "published_n",
                "pose_sha256",
            )
        }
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
    certs = {}
    for directory in [BENCH / "upstream_counters_native", HERE / "counters_repeat"]:
        if directory.is_dir():
            verify_counts(directory, a.jobs)
            source = str((directory / "certification.csv").relative_to(BENCH))
            for cert in rows(directory / "certification.csv"):
                if cert["status"] == "certified":
                    if cert["key"] in certs:
                        raise ValueError("Duplicate upstream count certificate")
                    certs[cert["key"]] = (cert, source)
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
                original_split=t["split"],
                current_exposure="revealed_diverse100",
                status=rec["status"] if rec else "pending",
                job_key=rec["key"] if rec else None,
            )
        )
        if rec:
            cell, modes = evaluate_row(rec, t, a.data, a.jobs, mapped_rmsd)
            cell["current_exposure"] = "revealed_diverse100"
            cell["counter_source"] = (
                "native" if cell["hunt_evals"] is not None else "unavailable"
            )
            if rec["key"] in certs:
                cert, source = certs[rec["key"]]
                if (
                    cert["stock_pose_sha256"] != rec["pose_sha256"]
                    or cert["stock_elf_sha256"] != rec["elf_sha256"]
                ):
                    raise ValueError(
                        "Stock coordinate or binary mismatch for certified upstream counts"
                    )
                for field in ("hunt_evals", "second_evals", "explicit_evals"):
                    cell[field] = int(cert[field])
                cell["counter_source"] = source
            cells.append(cell)
            ranks.extend(modes)
    write(inventory, a.output / "inventory.csv.gz")
    failure_fields = [
        "task_id",
        "engine",
        "seed",
        "key",
        "status",
        "exit_code",
        "timed_out",
        "timeout_s",
        "cpu_s",
        "wall_s",
        "peak_rss_kib",
        "published_n",
        "log",
        "log_sha256",
        "pose",
        "pose_sha256",
    ]
    failures = pd.DataFrame(
        [r for r in records if r["status"] != "ok"], columns=failure_fields
    )
    write(failures, a.output / "failures.csv.gz")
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
        failed_tasks = set(support.loc[support.status != "ok", "task_id"])
        valid_common = common - failed_tasks
        if valid_common:
            valid_support = support.loc[support.task_id.isin(valid_common)]
            matched = nominal[
                (nominal.seed == seed) & nominal.task_id.isin(valid_common)
            ]
            if len(matched) != len(valid_support) or not matched.status.eq("ok").all():
                raise ValueError(
                    "Missing nominal counterpart on paired frontier support"
                )
            both = pd.concat([matched, valid_support])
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
                        tasks=len(valid_common),
                        all_11_attempted_tasks=len(common),
                        excluded_failed_tasks=len(failed_tasks),
                        targets=valid_support.target.nunique(),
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
    old_tasks = set(
        pd.read_csv(BENCH / "structural/results/cells.csv.gz")
        .query("regime == 'native'")
        .task_id
    )
    write(budget_effects(frame, nominal, old_tasks), a.output / "budget_effects.csv.gz")
    write(seed_budget_effects(frame, nominal), a.output / "seed_budget_effects.csv.gz")
    write(matched_summary(frame, nominal), a.output / "matched_budget_summary.csv.gz")
    if a.verify:
        tables = (
            "inventory",
            "failures",
            "cells",
            "ranks",
            "summary",
            "paired",
            "frontier",
            "quantiles",
            "common_k",
            "budget_effects",
            "seed_budget_effects",
            "matched_budget_summary",
        )
        for name in tables:
            file = name + ".csv.gz"
            if table_bytes(a.output / file) != table_bytes(HERE / "results" / file):
                raise ValueError(f"Reconstructed checkpoint table differs: {name}")
        verified["independently_reconstructed_tables"] = len(tables)
    print(json.dumps(verified, indent=2))


if __name__ == "__main__":
    main()
