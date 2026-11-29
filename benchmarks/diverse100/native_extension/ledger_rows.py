"""Rebuild this continuation's cumulative ledger from the preserved cell and pair tables."""
import csv
import gzip
from collections import defaultdict
from pathlib import Path

import numpy as np

BENCH = Path(__file__).resolve().parents[1]
REPO = BENCH.parents[1]
ROUND_SOURCE = "93f31978c9dad95148bc4ae6c9e6440a1195ae55"


def read(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as stream:
        return list(csv.DictReader(stream))


def pose_metrics(runs, same_host):
    good = [r for r in runs if r["status"] == "ok"]
    metrics = {"observed": len(good)}
    if same_host:
        for field in ("cpu_s", "wall_s"):
            metrics[field] = sum(float(r[field]) for r in runs)
    if good:
        first = [float(r["top1_A"]) for r in good]
        metrics.update(mean_top1_A=np.mean(first), median_top1_A=np.median(first),
                       p95_A=np.quantile(first, .95))
        for field in ("best5_A", "oracle_A", "regret_A"):
            metrics["mean_" + field] = np.mean([float(r[field]) for r in good])
    return metrics


def rows(fields):
    sources = {r["engine"]: r["commit"] for r in read(BENCH / "engine_lock.csv")}
    data = []

    def add(engine, path, **values):
        values.update(round_source=ROUND_SOURCE, role=engine, engine_source=sources[engine],
                      evidence_file=path.relative_to(REPO).as_posix())
        data.append({field: str(values.get(field, "")) for field in fields})

    for path in (BENCH / "holdout_round/structure_results/cells.csv",
                 BENCH / "neutron_round/results/cells.csv"):
        strata = defaultdict(list)
        for cell in read(path):
            target = cell["target"]
            condition = (cell["task_id"].split("_")[-1] if target == "SLC5A2"
                         else cell["task_id"].removeprefix("CA2_"))
            strata[cell["engine"], cell["seed"], target, condition].append(cell)
        for (engine, seed, target, condition), group in sorted(strata.items()):
            add(engine, path, task="pose", cohort=f"followup_{condition}_nominal_{seed}",
                target=target, planned=4 if target == "SLC5A2" else 1,
                **pose_metrics(group, same_host=True))

    for panel in (BENCH / "affinity/bd2_extension", BENCH / "holdout_round/assay"):
        for arm in ("basic", "history"):
            path = panel / arm / "strata.csv"
            for r in read(path):
                add(r["engine"], path, task="affinity", cohort="followup_site_matched_" + r["endpoint"],
                    target=r["target"], assay=r["assay"], receptor=r["receptor"],
                    planned=r["molecules"], observed=r["molecules"], rho=r["rho"], tau_b=r["tau_b"],
                    correct_3x=r["ge3_credit"], pairs_3x=r["ge3_pairs"])

    for filename, cohort in (("historical_gates.csv", "historical_cpu_confirmation"),
                             ("gates.csv", "independent_exclusive_core_confirmation")):
        path = BENCH / "cost/independent" / filename
        for r in read(path):
            add(r["comparator"], path, task="cost_eligibility",
                cohort=f"{cohort}_{r['seed']}_against_{r['reference']}",
                target=r["task"].split("_")[0], receptor=r["task"], planned=1,
                observed=int(r["eligible"] == "True"))
    return data
