"""Reproduce the two post-outcome fixed-evaluator controls from registered raw native jobs."""

import argparse
import csv
from decimal import Decimal
import gzip
import itertools
import json
from pathlib import Path
import statistics
import tarfile
import tempfile

from fixed_pools import (
    ARMS,
    BASE,
    HERE,
    affinity_archive,
    affinity_inputs,
    metrics,
    score,
)
from archive_runs import restore
from verify_fixed import main as verify_scores

PANELS = (
    (BASE / "affinity/bd2_extension", "history/raw"),
    (BASE / "holdout_round/assay", "basic_raw"),
)


def data(work, panel, raw):
    cohort = work / panel.name
    inputs, jobs = cohort / "inputs", cohort / "jobs"
    inputs.mkdir(parents=True)
    with tarfile.open(panel / "inputs.tar.xz") as tar:
        tar.extractall(inputs, filter="data")
    restore(jobs, panel / raw)
    tasks = json.loads((panel / "freeze.json").read_text())["tasks"]
    expected = set(
        itertools.product((t["task_id"] for t in tasks), ARMS, (410017, 410029))
    )
    for item in affinity_inputs(panel, inputs, jobs):
        job = item[2]
        expected.remove((job["task_id"], job["engine"], job["seed"]))
        yield item
    if expected:
        raise ValueError(f"Missing cells in {panel}: {expected}")


def contrasts(output):
    with gzip.open(output / "scores.csv.gz", "rt") as src:
        rows = list(csv.DictReader(src))
    rows = [r for r in rows if r["scorer"] == ARMS[0]]
    native = [
        dict(**r, engine=r["driver"], score=Decimal(r["native_score"])) for r in rows
    ]
    strata, pairs = affinity_archive.analyze(native)
    key = lambda r: (r["assay"], r["engine"], r["stronger"], r["weaker"])
    source_pairs = {key(r): r for r in pairs}
    public = {}
    for panel, raw in PANELS:
        table = (
            panel / ("history" if raw.startswith("history") else "basic") / "pairs.csv"
        )
        public.update({key(r): r for r in metrics.read(table) if r["engine"] in ARMS})
    if public.keys() != source_pairs.keys() or any(
        float(public[k]["score_gap"]) != v["score_gap"] for k, v in source_pairs.items()
    ):
        raise ValueError(
            "Original signed pair gaps disagree with published native calculations"
        )
    fixed_pairs = metrics.read(output / "affinity_pairs.csv")
    by_assay = {(r["assay"], r["engine"]): r for r in strata}
    summary = []
    for fixed in metrics.read(output / "affinity_strata.csv"):
        assay, driver = fixed["assay"], fixed["engine"]
        scores = [r for r in rows if r["assay"] == assay and r["driver"] == driver]
        deltas = [
            abs(float(r["static_score"]) - float(r["native_score"])) for r in scores
        ]
        eligible = [
            r
            for r in fixed_pairs
            if r["assay"] == assay and r["engine"] == driver and float(r["fold"]) >= 3
        ]
        diffs = [float(r["credit"]) - source_pairs[key(r)]["credit"] for r in eligible]
        native_summary = by_assay[assay, driver]
        summary.append(
            dict(
                assay=assay,
                driver=driver,
                molecules=fixed["molecules"],
                ge3_pairs=len(eligible),
                native_credit=native_summary["ge3_credit"],
                fixed_credit=fixed["ge3_credit"],
                native_to_fixed_gains=sum(d > 0 for d in diffs),
                native_to_fixed_losses=sum(d < 0 for d in diffs),
                fixed_ties=sum(float(r["credit"]) == 0.5 for r in eligible),
                max_abs_score_change=max(deltas),
                median_abs_score_change=statistics.median(deltas),
            )
        )
    return summary


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=("run", "verify"))
    p.add_argument("--out", type=Path, default=HERE / "assay_followup_results")
    p.add_argument("--bins", type=Path)
    a = p.parse_args()
    if a.action == "run":
        if not a.bins:
            p.error("run requires --bins")
        a.out.mkdir(exist_ok=False, parents=True)
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            panels = [data(work, panel, raw) for panel, raw in PANELS]
            score(a, work, panels=panels, expected_affinity=92)
        metrics.write(a.out / "native_comparison.csv", contrasts(a.out))
    else:
        verify_scores(a.out, expected=184)
        with tempfile.TemporaryDirectory() as tmp:
            candidate = Path(tmp) / "comparison.csv"
            metrics.write(candidate, contrasts(a.out))
            if candidate.read_bytes() != (a.out / "native_comparison.csv").read_bytes():
                raise ValueError("Post-outcome comparison differs")
