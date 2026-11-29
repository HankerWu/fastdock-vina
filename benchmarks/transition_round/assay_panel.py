"""Recheck native scores against primary assay labels and measure correlated changes."""

import argparse
import csv
import json
import shutil
import statistics
import sys
import tarfile
import tempfile
from collections import defaultdict
from pathlib import Path

from scipy.stats import kendalltau, spearmanr

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
sys.path.insert(0, str(BENCH / "cumulative/affinity"))
import evaluate
import run
import verify

ARMS = ("official", "parent", "stable", "preimage", "candidate")
OUT = HERE / "affinity"
OLD = BENCH / "score_transfer_audit/results/affinity"


def tab(path):
    with path.open() as h:
        return list(csv.DictReader(h))


def archive(work, previous):
    OUT.mkdir(parents=True, exist_ok=True)
    for engine in ARMS:
        folder = (
            previous / "outputs/candidate"
            if engine == "preimage"
            else work / "outputs" / engine
        ) / "nominal"
        assert len(list(folder.glob("*.json"))) == 140
        with tarfile.open(OUT / (engine + ".tar.xz"), "w:xz") as t:
            for p in sorted(folder.iterdir()):
                t.add(p, arcname=str(Path("outputs") / engine / "nominal" / p.name))
    shutil.copyfile(work / "inputs.json", OUT / "inputs.json")


def analyze(work, dest):
    run.prepare(work)
    for engine in ARMS:
        with tarfile.open(OUT / (engine + ".tar.xz")) as arc:
            arc.extractall(work, filter="data")
    evaluate.ENGINES = ARMS
    evaluate.STAGES = ("nominal",)
    evaluate.analyze(work, dest)
    receipt = verify.independent(work, dest)
    ledger = json.loads((OUT / "inputs.json").read_text())
    assert ledger["files"] == json.loads((work / "inputs.json").read_text())["files"]
    historical = {
        "official": "8eb4040",
        "parent": "05ec6ed",
        "stable": "1c672a8",
        "preimage": "research",
    }
    raw = tab(OLD / "first_poses.csv")
    known = {(r["source"], r["receptor"], r["compound"], r["seed"]): r for r in raw}
    identities = {k: 0 for k in historical}
    for r in tab(dest / "runs.csv"):
        arm = r["engine"]
        if arm in historical:
            prev = known[historical[arm], r["receptor"], r["compound"], r["seed"]]
            assert r["output_sha256"] == prev["pool_sha256"]
            key = f'{r["receptor"]}_{r["compound"]}_{r["seed"]}.json'
            current = json.loads((work / "outputs" / arm / "nominal" / key).read_text())
            assert current["binary_sha256"] == prev["binary_sha256"]
            identities[arm] += 1
    assert list(identities.values()) == [140] * 4
    receipt["identical_historical_full_native_pools"] = identities
    (dest / "verification.json").write_text(json.dumps(receipt, indent=2) + "\n")

    paired = defaultdict(dict)
    for p in tab(dest / "pairs.csv"):
        if float(p["fold"]) >= 3:
            paired[
                tuple(
                    p[k]
                    for k in (
                        "target",
                        "assay",
                        "endpoint",
                        "receptor",
                        "stronger",
                        "weaker",
                    )
                )
            ][p["engine"]] = p
    changes = []
    for k, arms in paired.items():
        assert set(arms) == set(ARMS)
        for arm in ARMS[:-1]:
            base, cand = arms[arm], arms["candidate"]
            changes.append(
                dict(
                    zip(
                        (
                            "target",
                            "assay",
                            "endpoint",
                            "receptor",
                            "stronger",
                            "weaker",
                        ),
                        k,
                    ),
                    fold=cand["fold"],
                    same_scaffold=cand["same_scaffold"],
                    baseline=arm,
                    baseline_gap=base["weaker_minus_stronger"],
                    candidate_gap=cand["weaker_minus_stronger"],
                    credit_delta=float(cand["credit"]) - float(base["credit"]),
                )
            )
    evaluate.write(dest / "paired_margins.csv", changes)
    fractions = defaultdict(list)
    for r in tab(dest / "assays.csv"):
        fractions[r["engine"], r["target"]].append(
            float(r["correct_3x"]) / int(r["pairs_3x"])
        )
    targets = sorted({t for a, t in fractions})
    block = []
    for arm in ARMS:
        rate = {t: statistics.mean(fractions[arm, t]) for t in targets}
        row = dict(arm=arm, **rate, target_mean=statistics.mean(rate.values()))
        differences = [
            rate[t] - statistics.mean(fractions["candidate", t]) for t in targets
        ]
        leave = [
            -statistics.mean(differences[:i] + differences[i + 1 :])
            for i in range(len(targets))
        ]
        block.append(
            dict(
                row,
                min_leave_one_target_delta=min(leave),
                max_leave_one_target_delta=max(leave),
            )
        )
    evaluate.write(dest / "target_blocks.csv", block)

    series = defaultdict(list)
    for r in tab(dest / "ligands.csv"):
        series[
            tuple(r[k] for k in ("engine", "target", "assay", "receptor", "scaffold"))
        ].append(r)
    scaffolds = []
    for k, group in series.items():
        valid = [r for r in group if r["score"] != ""]
        x = [float(r["value_nM"]) for r in valid]
        y = [float(r["score"]) for r in valid]
        defined = len(set(x)) > 1 and len(set(y)) > 1
        splits = [
            p[k[0]]
            for key, p in paired.items()
            if key[:2] == k[1:3]
            and key[3] == k[3]
            and {key[4], key[5]} <= {r["compound"] for r in group}
        ]
        scaffolds.append(
            dict(
                zip(("engine", "target", "assay", "receptor", "scaffold"), k),
                planned=len(group),
                scored=len(valid),
                rho=spearmanr(x, y).statistic if defined else "",
                tau_b=kendalltau(x, y).statistic if defined else "",
                pairs_3x=len(splits),
                correct_3x=sum(float(p["credit"]) for p in splits if p["credit"] != ""),
            )
        )
    evaluate.write(dest / "scaffolds.csv", scaffolds)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--archive", nargs=2, type=Path, metavar=("FOUR_ARM_WORK", "PREIMAGE_WORK")
    )
    parser.add_argument("--write", action="store_true")
    a = parser.parse_args()
    if a.archive:
        archive(*a.archive)
    with tempfile.TemporaryDirectory() as tmp:
        w = Path(tmp)
        dest = OUT if a.write else w / "results"
        analyze(w, dest)
        if not a.write:
            for p in dest.iterdir():
                assert p.read_bytes() == (OUT / p.name).read_bytes(), p.name
        print((dest / "verification.json").read_text())
