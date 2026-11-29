"""Recompute cumulative ledger rows from the release's complete per-run and per-assay measurements."""

from collections import Counter, defaultdict
import csv
import gzip
import hashlib
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REGISTERED = "831bfa58bf1e96d046ae7118e032e7a47ca39ed6"


def rows(fields):
    with (HERE / "engine_lock.csv").open() as f:
        commits = {r["engine"]: r["commit"] for r in csv.DictReader(f)}
    records = []

    def add(engine, path, **values):
        line = dict(
            round_source=REGISTERED,
            role=engine,
            engine_source=commits[engine],
            evidence_file=path.relative_to(HERE.parents[1]).as_posix(),
            **values,
        )
        records.append({field: str(line.get(field, "")) for field in fields})

    cells = HERE / "structural/results/cells.csv.gz"
    groups = defaultdict(list)
    with gzip.open(cells, "rt") as f:
        for row in csv.DictReader(f):
            groups[
                (row["engine"], row["regime"], row["seed"], row["task_type"])
            ].append(row)
    with (HERE / "panel/tasks.csv").open() as f:
        tasks = list(csv.DictReader(f))
    subset = {}
    for t in sorted(
        tasks, key=lambda r: hashlib.sha256(r["task_id"].encode()).hexdigest()
    ):
        subset.setdefault(t["family"], t)
    plans = {}
    for engine in commits:
        for regime, seed, selected in (
            ("nominal", "410017", tasks),
            ("nominal", "410029", subset.values()),
            ("native", "410017", subset.values()),
        ):
            for kind, num in Counter(t["task_type"] for t in selected).items():
                plans[engine, regime, seed, kind] = num
    if {k: len(v) for k, v in groups.items()} != plans:
        raise ValueError("Ledger snapshot lacks the complete registered task schedule")
    for (engine, regime, seed, kind), runs in sorted(groups.items()):
        valid = [r for r in runs if r["status"] == "ok"]

        def values(key):
            return np.array([float(r[key]) for r in valid])

        def mean(key):
            return float(values(key).mean()) if valid else ""

        add(
            engine,
            cells,
            task="pose",
            cohort=f"diverse100_{kind}_{regime}_seed{seed}_sample",
            target="ALL",
            planned=len(runs),
            observed=len(valid),
            mean_top1_A=mean("top1_A"),
            median_top1_A=np.median(values("top1_A")) if valid else "",
            p95_A=np.quantile(values("top1_A"), 0.95) if valid else "",
            mean_best5_A=mean("best5_A"),
            mean_oracle_A=mean("oracle_A"),
            mean_regret_A=mean("regret_A"),
            cpu_s=sum(float(r["cpu_s"]) for r in runs),
            wall_s=sum(float(r["wall_s"]) for r in runs),
        )
    assays = HERE / "affinity/combined/strata.csv"
    with assays.open() as f:
        for r in csv.DictReader(f):
            add(
                r["engine"],
                assays,
                task="affinity",
                cohort=f"diverse100_chembl37_{r['endpoint']}_nominal",
                target=r["target"],
                assay=r["assay"],
                receptor=r["receptor"],
                planned=r["molecules"],
                observed=r["molecules"],
                rho=r["rho"],
                tau_b=r["tau_b"],
                correct_3x=r["ge3_credit"],
                pairs_3x=r["ge3_pairs"],
            )
    return records
