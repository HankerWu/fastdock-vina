"""Independently reproduce every rank and both ordered decompositions from original coordinates."""

import argparse
import csv
import json
import statistics
import tarfile
from collections import defaultdict
from pathlib import Path

from measure import check_cost_counts, errors, reference, sha, write_csv

HERE = Path(__file__).resolve().parent
PANEL = HERE.parent / "geometry_comparison/upstream/four_versions"
SOLVERS = ("e7031e9", "2326430")


def analyze(data):
    for name, digest in json.loads((data / "manifest.json").read_text()).items():
        assert sha((data / name).read_bytes()) == digest
    inputs = json.loads((PANEL / "inputs.json").read_text())
    fixtures = HERE.parents[1] / inputs["archive"]
    assert sha(fixtures.read_bytes()) == inputs["sha256"]
    with tarfile.open(fixtures) as inp:
        metas = {
            p: json.loads(inp.extractfile(p + "/preparation.json").read())
            for p in inputs["inputs"]
        }
    cells = list(csv.DictReader((data / "cells.csv").open()))
    ranks = {
        (r["key"], r["mode"], int(r["rank"])): float(r["rmsd"])
        for r in csv.DictReader((data / "ranks.csv").open())
    }
    idx = {}
    raw_ranks = 0
    max_error = 0.0
    with tarfile.open(data / "outputs.tar.xz") as t:
        raw = {item.name: t.extractfile(item).read() for item in t if item.isfile()}
    with tarfile.open(PANEL / "bfgs_results/raw.tar.xz") as t:
        old = {
            item.name: t.extractfile(item).read()
            for item in t
            if item.isfile() and item.name.endswith(".pdbqt")
        }
    for r in cells:
        rp, mode = r["key"], r["mode"]
        pool = raw[f"raw/{mode}/{rp}.pdbqt"]
        assert sha(pool) == r["pool_sha256"]
        if mode in ("native", "self"):
            assert pool == old[rp + ".pdbqt"]
        q, rev = metas[r["query"]], metas[r["receiver"]]
        rs = errors(pool.decode(), q["serial"], reference(q, rev))
        for i, v in enumerate(rs, 1):
            max_error = max(max_error, abs(ranks[rp, mode, i] - v))
            raw_ranks += 1
        assert len(rs) == int(r["modes"])
        item = {
            "first": rs[0],
            "oracle": min(rs),
            "regret": rs[0] - min(rs),
            "best5": min(rs[:5]),
            "eg": sum(
                int(r[k]) for k in ("hunt_evals", "second_evals", "explicit_evals")
            ),
            "hunts": sum(map(int, r["workers"].split(","))),
        }
        key = (r["target"], r["query"], r["receiver"], int(r["seed"]))
        assert (key, r["arm"], mode) not in idx
        idx[key, r["arm"], mode] = item
        workers = list(map(int, r["workers"].split(",")))
        assert workers == check_cost_counts(raw[f"raw/{mode}/{rp}.log"].decode(), r)
        for i, length in enumerate(workers, 1):
            tape = raw[
                f"tapes/{r['query']}-{r['receiver']}-{r['seed']}-{r['donor']}.{i}"
            ].splitlines()
            assert len(tape) == length
    assert len(cells) == 160 and len(ranks) == raw_ranks and max_error < 1e-10
    keys = sorted({k[0] for k in idx})
    contrasts = []
    for k in keys:
        for donor, to in (SOLVERS, SOLVERS[::-1]):
            values = [
                idx[k, donor, "native"],
                idx[k, to, "schedule"],
                idx[k, to, "count"],
                idx[k, to, "native"],
            ]
            for name, l, r in [
                ("solver", 0, 1),
                ("stream", 1, 2),
                ("length", 2, 3),
                ("total", 0, 3),
            ]:
                contrasts.append(
                    dict(
                        target=k[0],
                        query=k[1],
                        receiver=k[2],
                        seed=k[3],
                        donor=donor,
                        recipient=to,
                        effect=name,
                        **{
                            metric: values[r][metric] - values[l][metric]
                            for metric in values[0]
                        },
                    )
                )
    grouped = defaultdict(list)
    for row in contrasts:
        for target in (row["target"], "ALL"):
            grouped[target, row["donor"], row["effect"]].append(row)
    summary = []
    for (target, donor, effect), g in sorted(grouped.items()):
        summary.append(
            dict(
                target=target,
                donor=donor,
                effect=effect,
                n=len(g),
                **{
                    m: statistics.mean(r[m] for r in g)
                    for m in ("first", "oracle", "regret", "best5", "eg", "hunts")
                },
                min_first=min(r["first"] for r in g),
                max_first=max(r["first"] for r in g),
            )
        )
    info = {
        "independent_svd_checked_ranks": raw_ranks,
        "max_abs_angstrom": max_error,
        "runs": len(cells),
        "exact_historical_native_or_self_pools": 80,
        "complete_historical_inputs": 20,
        "distinct_targets": 5,
        "process_cpu_s": sum(float(r["cpu_s"]) for r in cells),
        "summed_job_wall_s": sum(float(r["wall_s"]) for r in cells),
        "peak_rss_kib": max(int(r["peak_rss_kib"]) for r in cells),
        "total_eg": sum(v["eg"] for v in idx.values()),
    }
    return {
        "effects.csv": write_csv(contrasts),
        "summary.csv": write_csv(summary),
        "verified.json": json.dumps(info, indent=2) + "\n",
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("data", type=Path, nargs="?", default=HERE / "results")
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    for name, result in analyze(a.data).items():
        f = a.data / name
        if a.write:
            f.write_text(result)
        else:
            assert f.read_text() == result, name
    print((a.data / "verified.json").read_text(), end="")
