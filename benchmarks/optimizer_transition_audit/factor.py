"""Execute and independently score the historical optimizer semantics factorial."""

import argparse
import csv
import hashlib
import json
import os
import re
import shutil
import statistics
import tarfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from measure import check_cost_counts, errors, reference, sha, write_csv
from transplant import HERE, PANEL, run_panel

MODES = ("legacy", "guard", "stop", "repair", "actual")
BASELINE = {"legacy": "e7031e9", "repair": "2326430"}


def job(args):
    f, binary, work, mode = args
    os.environ["FD_BFGS_FACTOR"] = mode
    # Use a known schema label to request native passive stage counters in run_panel.
    arm = BASELINE.get(mode, "2326430")
    out = work / "raw" / mode
    row, ranks = run_panel.dock((arm, binary, out, f))
    assert row["status"] == "ok", row
    log = (out / (row["key"] + ".log")).read_text()
    matches = re.findall(r"^FACTOR_COUNTS (\d+) (\d+) (\d+) (\d+)$", log, re.MULTILINE)
    assert len(matches) == 1, matches
    row["mode"] = mode
    row["source"] = arm if mode in BASELINE else "2326430+factor"
    for field, v in zip(
        ("non_descent", "exhausted", "failed_secants", "failed_updates"), matches[0]
    ):
        row[field] = int(v)
    return row, [dict(r, mode=mode) for r in ranks]


def seeds():
    return [
        int.from_bytes(
            hashlib.sha256(f"FastDock-BFGS-replication-v1/{i}".encode()).digest()[:4],
            "big",
        )
        % 2147483646
        + 1
        for i in range(8)
    ]


def execute(work, build, jobs, new_seeds):
    work.mkdir(parents=True, exist_ok=False)
    fixtures = [p for p in run_panel.panel(work / "fixtures") if p[0] == "reciprocal"]
    assert len(fixtures) == 20
    if new_seeds:
        fixtures = [
            (*f[:5], seed, f[6]) for f in fixtures if f[5] == 85231 for seed in seeds()
        ]
        assert len(fixtures) == 80
    for m in MODES:
        (work / "raw" / m).mkdir(parents=True)
    queue = [(f, build / "bin/vina", work, m) for f in fixtures for m in MODES]
    if new_seeds:

        def order(item):
            f, _, _, m = item
            return sha(f"{f[2]['pdb']}/{f[3]['pdb']}/{f[5]}/{m}".encode())

        queue.sort(key=order)
    with ProcessPoolExecutor(jobs) as pool:
        runs = list(pool.map(job, queue))
    run_panel.csvfile(work / "cells.csv", [c for c, _ in runs])
    run_panel.csvfile(work / "ranks.csv", [r for _, g in runs for r in g])
    targets = sorted({row["target"] for row, _ in runs}) if new_seeds else ["ALL"]
    names = ["cells.csv", "ranks.csv", "factor_build.json", "build.log"]
    for target in targets:
        archive = "outputs.tar.xz" if target == "ALL" else f"outputs-{target}.tar.xz"
        names.append(archive)
        with tarfile.open(work / archive, "w:xz", preset=4) as tar:
            for row, _ in sorted(
                runs, key=lambda result: (result[0]["mode"], result[0]["key"])
            ):
                if target != "ALL" and row["target"] != target:
                    continue
                for suffix in (".log", ".pdbqt"):
                    file = work / "raw" / row["mode"] / (row["key"] + suffix)
                    tar.add(file, arcname=file.relative_to(work))
    shutil.copy2(build / "factor_build.json", work)
    shutil.copy2(build / "build.log", work)
    (work / "manifest.json").write_text(
        json.dumps({n: sha((work / n).read_bytes()) for n in names}, indent=2) + "\n"
    )


def tables(work, new_seeds=False):
    for name, h in json.loads((work / "manifest.json").read_text()).items():
        assert sha((work / name).read_bytes()) == h
    a = json.loads((PANEL / "inputs.json").read_text())
    fx = HERE.parents[1] / a["archive"]
    assert sha(fx.read_bytes()) == a["sha256"]
    with tarfile.open(fx) as tf:
        metas = {
            p: json.loads(tf.extractfile(p + "/preparation.json").read())
            for p in a["inputs"]
        }
    historical = {
        r["key"]: r for r in csv.DictReader((PANEL / "bfgs_results/cells.csv").open())
    }
    cells = list(csv.DictReader((work / "cells.csv").open()))
    ranks = {
        (r["mode"], r["key"], int(r["rank"])): float(r["rmsd"])
        for r in csv.DictReader((work / "ranks.csv").open())
    }
    idx = {}
    checked = controls = 0
    max_abs = 0.0
    raw = {}
    for archive in sorted(work.glob("outputs*.tar.xz")):
        with tarfile.open(archive) as t:
            for item in t:
                if item.isfile():
                    assert item.name not in raw
                    raw[item.name] = t.extractfile(item).read()
    with tarfile.open(PANEL / "bfgs_results/raw.tar.xz") as t:
        old = {
            item.name: t.extractfile(item).read()
            for item in t
            if item.isfile() and item.name.endswith(".pdbqt")
        }
    for c in cells:
        mode, key = c["mode"], c["key"]
        name = f"raw/{mode}/{key}"
        coords = raw[name + ".pdbqt"]
        log = raw[name + ".log"].decode()
        assert sha(coords) == c["pool_sha256"]
        check_cost_counts(log, c)
        counters = list(
            map(int, re.search(r"^FACTOR_COUNTS (.+)$", log, re.MULTILINE)[1].split())
        )
        fields = ("non_descent", "exhausted", "failed_secants", "failed_updates")
        assert counters == [int(c[f]) for f in fields]
        if mode in BASELINE and not new_seeds:
            assert coords == old[key + ".pdbqt"]
            for field in ("hunt_evals", "second_evals", "explicit_evals"):
                assert historical[key][field] == c[field]
            controls += 1
        q, rc = metas[c["query"]], metas[c["receiver"]]
        vals = errors(coords.decode(), q["serial"], reference(q, rc))
        for i, v in enumerate(vals, 1):
            max_abs = max(max_abs, abs(ranks[mode, key, i] - v))
            checked += 1
        cell = (c["target"], c["query"], c["receiver"], int(c["seed"]))
        assert (cell, mode) not in idx
        idx[cell, mode] = dict(
            first=vals[0],
            best5=min(vals[:5]),
            oracle=min(vals),
            regret=vals[0] - min(vals),
            eg=sum(int(c[f]) for f in ("hunt_evals", "second_evals", "explicit_evals")),
            **dict(zip(fields, counters)),
        )
    assert (
        checked == len(ranks)
        and max_abs < 1e-10
        and controls == (0 if new_seeds else 40)
        and len(idx) == (400 if new_seeds else 100)
    )
    keys = sorted({k for k, m in idx})
    deltas = []
    summary = []
    comparisons = {
        "guard_on_continue": ("guard", "legacy"),
        "guard_on_stop": ("repair", "stop"),
        "stop_without_guard": ("stop", "legacy"),
        "stop_with_guard": ("repair", "guard"),
        "actual_scalar_on_continue": ("actual", "legacy"),
        "repair_total": ("repair", "legacy"),
    }
    for k in keys:
        contrasts = {
            name: {v: idx[k, b][v] - idx[k, a][v] for v in idx[k, b]}
            for name, (b, a) in comparisons.items()
        }
        contrasts["interaction"] = {
            v: contrasts["guard_on_stop"][v] - contrasts["guard_on_continue"][v]
            for v in idx[k, "repair"]
        }
        for metric, row in contrasts.items():
            deltas.append(
                dict(
                    target=k[0],
                    query=k[1],
                    receiver=k[2],
                    seed=k[3],
                    contrast=metric,
                    **row,
                )
            )
    for target in ["ALL"] + sorted({k[0] for k in keys}):
        for mode in MODES:
            sub = [idx[k, mode] for k in keys if target == "ALL" or k[0] == target]
            summary.append(
                dict(
                    target=target,
                    mode=mode,
                    n=len(sub),
                    **{v: statistics.mean(r[v] for r in sub) for v in sub[0]},
                )
            )
    cost = {
        "runs": len(cells),
        "source_endpoint_pools_and_counts": controls,
        "independent_svd_checked_ranks": checked,
        "max_abs_angstrom": max_abs,
        "cpu_s": sum(float(r["cpu_s"]) for r in cells),
        "summed_job_wall_s": sum(float(r["wall_s"]) for r in cells),
        "peak_rss_kib": max(int(r["peak_rss_kib"]) for r in cells),
        "total_eg": sum(r["eg"] for r in idx.values()),
    }
    output = {
        "contrasts.csv": write_csv(deltas),
        "summary.csv": write_csv(summary),
        "verified.json": json.dumps(cost, indent=2) + "\n",
    }

    if new_seeds:
        assert sorted({k[3] for k in keys}) == sorted(seeds())
        old = list(csv.DictReader((HERE / "factors/contrasts.csv").open()))
        output.update(seed_summary(deltas, old))
    return output


def seed_summary(deltas, old):
    targets = sorted({r["target"] for r in deltas})
    rows = []
    individual = []
    for target in ["ALL", *targets]:
        for contrast in sorted({r["contrast"] for r in deltas}):

            def group(records, contrast=contrast, target=target):
                return [
                    r
                    for r in records
                    if r["contrast"] == contrast
                    and (target == "ALL" or r["target"] == target)
                ]

            selected = group(deltas)
            seed_means = []
            for seed in seeds():
                g = [r["first"] for r in selected if r["seed"] == seed]
                assert len(g) == (10 if target == "ALL" else 2)
                mean = statistics.mean(g)
                individual.append(
                    {
                        "target": target,
                        "contrast": contrast,
                        "seed": seed,
                        "n": len(g),
                        "mean_first": mean,
                    }
                )
                seed_means.append(mean)
            leave = (
                [
                    statistics.mean(r["first"] for r in selected if r["target"] != t)
                    for t in targets
                ]
                if target == "ALL"
                else []
            )
            new = statistics.mean(seed_means)
            previous = statistics.mean(float(r["first"]) for r in group(old))
            rows.append(
                {
                    "target": target,
                    "contrast": contrast,
                    "cells": len(selected),
                    "mean": new,
                    "previous": previous,
                    "new_minus_previous": new - previous,
                    "seed_min": min(seed_means),
                    "seed_median": statistics.median(seed_means),
                    "seed_max": max(seed_means),
                    "seed_sd": statistics.pstdev(seed_means),
                    "negative": sum(v < -1e-8 for v in seed_means),
                    "positive": sum(v > 1e-8 for v in seed_means),
                    "ties": sum(abs(v) <= 1e-8 for v in seed_means),
                    "leave_target_out_min": min(leave, default=""),
                    "leave_target_out_max": max(leave, default=""),
                }
            )
    return {
        "seed_summary.csv": write_csv(rows),
        "seed_effects.csv": write_csv(individual),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path, nargs="?", default=HERE / "factors")
    p.add_argument("--build", type=Path)
    p.add_argument("--jobs", type=int, default=2)
    p.add_argument("--write", action="store_true")
    p.add_argument("--new-seeds", action="store_true")
    a = p.parse_args()
    if a.build:
        execute(a.work.resolve(), a.build.resolve(), a.jobs, a.new_seeds)
    for n, s in tables(a.work, a.new_seeds).items():
        if a.build or a.write:
            (a.work / n).write_text(s)
        else:
            assert (a.work / n).read_text() == s, n
    print((a.work / "verified.json").read_text(), end="")
