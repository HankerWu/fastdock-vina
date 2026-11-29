"""Rebuild all four/five-source structural comparisons from native cell receipts."""
import argparse
from collections import defaultdict
import json
from pathlib import Path
import statistics
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
HISTORY = BENCH / "rebaseline_search"
FOUR = BENCH / "geometry_comparison/upstream/four_versions"
sys.path.insert(0, str(FOUR))
from evaluate import read, quantiles
from run_panel import csvfile

MEASURES = ("first", "best5", "best", "regret")


def dataset():
    primary_defaults = {r["key"]: r for r in read(FOUR / "results/cells.csv")
                        if r["arm"] == "official" and r["cohort"] == "default"}
    for panel, old, new in (
        ("fixed", HISTORY / "comparison", HERE / "fixed"),
        ("eight_streams", HISTORY / "seeds/comparison", HERE / "seeds"),
    ):
        for row in read(old / "cells.csv"):
            if panel == "fixed":
                row = primary_defaults.get(row["key"], row)
            arm = "preimage" if row["arm"] == "candidate" else row["arm"]
            yield dict(row, panel=panel, arm=arm)
        for row in read(new / "cells.csv"):
            yield dict(row, panel=panel)
    for row in read(FOUR / "default_completion/completed_defaults.csv"):
        if row["used_900s"] == "True":
            yield dict(row, panel="supplement")
    for family in ("ADRB2", "XIAP"):
        for row in read(HERE / "external" / family / "cells.csv"):
            yield dict(row, panel="prospective")
    confirm = json.loads((HERE / "cost/confirmation.json").read_text())
    seeds = {"190121", "190147"}
    for row in read(HERE / "cost/cells.csv"):
        direction = row["query"] + "-" + row["receiver"]
        if row["seed"] in seeds and row["cohort"].startswith("budget0-"):
            match = confirm[direction][row["seed"]]["accepted"]
            yield dict(row, panel="cost_confirmation", cohort="matched" if match else "unmatched")


def grouped_rows():
    rows = list(dataset())
    # Initial 180-second outcome and registered 900-second completion are both
    # preserved. The second stratum describes the five native defaults.
    defaults = {(r["arm"], r["query"], r["receiver"], r["seed"]): r for r in rows
                if r["panel"] == "supplement"}
    finished = []
    for row in rows:
        if row["panel"] == "fixed" and row["cohort"] == "default":
            key = tuple(row[k] for k in ("arm", "query", "receiver", "seed"))
            row = defaults.get(key, row)
            finished.append(dict(row, cohort="default_completed", panel="fixed"))
    return [r for r in rows if r["panel"] != "supplement"] + finished


def analyze(out):
    out.mkdir(parents=True, exist_ok=True)
    groups = defaultdict(list)
    pairs = defaultdict(dict)
    for r in grouped_rows():
        for target in ("ALL", r["target"]):
            groups[(r["panel"], r["cohort"], target, r["arm"])].append(r)
        case = tuple(r[k] for k in ("panel", "cohort", "target", "query", "receiver", "seed"))
        assert r["arm"] not in pairs[case], case
        pairs[case][r["arm"]] = r
    summary, deltas = [], []
    for (panel, cohort, target, arm), subset in sorted(groups.items()):
        valid = [r for r in subset if r["status"] == "ok"]
        x = np.array([float(r["first"]) for r in valid])
        qs = quantiles(x, np.full(len(x), 1 / len(x)), (0.25, 0.5, 0.75, 0.9, 0.95)) if len(x) else [None] * 5
        summary.append(dict(panel=panel, cohort=cohort, target=target, arm=arm, scheduled=len(subset),
                            valid=len(valid), empty=sum(r["status"] == "empty" for r in subset),
                            failed=sum(r["status"] not in ("ok", "empty") for r in subset),
                            gt5=sum(x > 5), gt10=sum(x > 10),
                            **dict(zip(("q1", "median", "q3", "p90", "p95"), qs, strict=True)),
                            **{"mean_"+k: statistics.mean(float(r[k]) for r in valid) if valid else None for k in MEASURES},
                            cpu_s=sum(float(r["cpu_s"]) for r in subset),
                            sum_job_wall_s=sum(float(r["wall_s"]) for r in subset),
                            max_job_peak_rss_kib=max(int(r["peak_rss_kib"]) for r in subset)))
    for case, arms in sorted(pairs.items()):
        candidate = arms["candidate"]
        assert all(a in arms for a in ("official", "parent", "stable"))
        for arm, r in sorted(arms.items()):
            if arm == "candidate":
                continue
            valid = candidate["status"] == r["status"] == "ok"
            row = dict(zip(("panel", "cohort", "target", "query", "receiver", "seed"), case))
            row.update(baseline=arm, baseline_status=r["status"], candidate_status=candidate["status"],
                       baseline_cpu_s=r["cpu_s"], candidate_cpu_s=candidate["cpu_s"],
                       **{"delta_"+k: float(candidate[k])-float(r[k]) if valid else None for k in MEASURES})
            if valid:
                assert abs(row["delta_first"]-row["delta_best"]-row["delta_regret"]) < 1e-10
            deltas.append(row)
    csvfile(out / "summary.csv", summary)
    csvfile(out / "paired.csv", deltas)
    uncertainty = []
    for panel, cohort, arm in sorted({(r["panel"],r["cohort"],r["baseline"]) for r in deltas}):
        bytarget = defaultdict(list)
        for r in deltas:
            if (r["panel"], r["cohort"], r["baseline"]) == (panel,cohort,arm) and r["delta_first"] is not None:
                bytarget[r["target"]].append(r["delta_first"])
        means = [statistics.mean(v) for v in bytarget.values()]
        omit = [statistics.mean(means[:i]+means[i+1:]) for i in range(len(means))] if len(means)>1 else []
        uncertainty.append(dict(panel=panel,cohort=cohort,baseline=arm,targets=len(means),
                                target_equal_mean=statistics.mean(means) if means else None,
                                min_target=min(means, default=None),max_target=max(means,default=None),
                                min_leave_one_target_out=min(omit, default=None),max_leave_one_target_out=max(omit,default=None)))
    csvfile(out / "target_uncertainty.csv", uncertainty)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    if p.parse_args().write:
        analyze(HERE / "comparison")
    else:
        with tempfile.TemporaryDirectory() as d:
            tmp = Path(d)
            analyze(tmp)
            for f in tmp.iterdir():
                assert f.read_bytes() == (HERE / "comparison" / f.name).read_bytes(), f.name
