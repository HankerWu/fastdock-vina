#!/usr/bin/env python3
"""Report the paired FastDock versus official AutoDock Vina benchmark."""

import argparse
import csv
from hashlib import sha256
import json
import math
from pathlib import Path
import random
from statistics import mean, median


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CSV = ROOT / "benchmarks/target100/results.csv"
ENGINE_IDS = {"official": "official-v1-2-7", "fastdock": "current-lto"}
BOOTSTRAP_SEED = 240317
BOOTSTRAP_DRAWS = 10_000


def geomean(log_ratios):
    return math.exp(mean(log_ratios))


def wall_interval(ratios):
    logs = [math.log(ratio) for ratio in ratios]
    rng = random.Random(BOOTSTRAP_SEED)
    draws = sorted(
        sum(rng.choices(logs, k=len(logs))) / len(logs) for _ in range(BOOTSTRAP_DRAWS)
    )
    return geomean(logs), math.exp(draws[249]), math.exp(draws[9749])


def read_rows(path):
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if not rows or len({row["target_id"] for row in rows}) != len(rows):
        raise ValueError("expected one row per unique target")
    return rows


def summarize(rows):
    wall_official = [float(row["official_wall_s"]) for row in rows]
    wall_fastdock = [float(row["fastdock_wall_s"]) for row in rows]
    cpu_official = [float(row["official_cpu_s"]) for row in rows]
    cpu_fastdock = [float(row["fastdock_cpu_s"]) for row in rows]
    wall_ratios = [ref / fast for ref, fast in zip(wall_official, wall_fastdock)]
    estimate, low, high = wall_interval(wall_ratios)
    return {
        "targets": len(rows),
        "wall_geomean_speedup": estimate,
        "wall_ci95": [low, high],
        "wall_min_speedup": min(wall_ratios),
        "wall_max_speedup": max(wall_ratios),
        "cpu_geomean_speedup": geomean(
            [math.log(ref / fast) for ref, fast in zip(cpu_official, cpu_fastdock)]
        ),
        "fastdock_faster_targets": sum(ratio > 1 for ratio in wall_ratios),
        "byte_identical_pdbqt": sum(
            row["official_pdbqt_sha256"] == row["fastdock_pdbqt_sha256"] for row in rows
        ),
        "official_total_wall_s": sum(wall_official),
        "fastdock_total_wall_s": sum(wall_fastdock),
        "official_total_cpu_s": sum(cpu_official),
        "fastdock_total_cpu_s": sum(cpu_fastdock),
        "official_median_peak_rss_mib": median(
            int(row["official_peak_rss_kib"]) / 1024 for row in rows
        ),
        "fastdock_median_peak_rss_mib": median(
            int(row["fastdock_peak_rss_kib"]) / 1024 for row in rows
        ),
    }


def load_record(case_dir, target_id, engine_id):
    record = json.loads((case_dir / f"{engine_id}.json").read_text())
    data = (case_dir / f"{engine_id}.pdbqt").read_bytes()
    if (
        (record["target_id"], record["engine"]) != (target_id, engine_id)
        or record["exit_code"] != 0
        or not record["success"]
        or sha256(data).hexdigest() != record["pdbqt_sha256"]
    ):
        raise ValueError(f"{target_id} {engine_id} is incomplete or does not match the pose hash")
    scores = [
        float(line.split()[3]) for line in data.splitlines()
        if line.startswith(b"REMARK VINA RESULT:")
    ]
    if not scores or len(scores) != record["modes"] or scores[0] != record["best_kcal_mol"]:
        raise ValueError(f"{target_id} {engine_id} scores disagree with the measurement")
    return record, scores


def export_results(run, path):
    resolved = json.loads((run / "resolved.json").read_text())
    panel = resolved["panel"]
    if len(panel) != 100 or len({case["target_id"] for case in panel}) != 100:
        raise ValueError("the public comparison requires 100 distinct targets")
    rows = []
    for case in panel:
        target_id = case["target_id"]
        folder = run / "cases" / target_id
        official, official_scores = load_record(folder, target_id, ENGINE_IDS["official"])
        fastdock, fastdock_scores = load_record(folder, target_id, ENGINE_IDS["fastdock"])
        if (
            official["seed"] != resolved["search"]["seed"]
            or official["seed"] != fastdock["seed"]
            or official["cores"] != fastdock["cores"]
            or official["order"] == fastdock["order"]
        ):
            raise ValueError(f"{target_id} runs were not paired on the same seed and cores")
        row = {
            "target_id": target_id,
            "target": case["target"],
            "seed": official["seed"],
            "cores": ",".join(map(str, official["cores"])),
        }
        for name, record, scores in (
            ("official", official, official_scores), ("fastdock", fastdock, fastdock_scores)
        ):
            for key in ("order", "wall_s", "cpu_s", "peak_rss_kib", "pdbqt_sha256"):
                row[f"{name}_{key}"] = record[key]
            row[f"{name}_scores_kcal_mol"] = json.dumps(scores, separators=(",", ":"))
        rows.append(row)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-csv", type=Path, default=DEFAULT_CSV)
    parser.add_argument("--from-run", type=Path, help="export from benchmark_targets.py results")
    args = parser.parse_args()
    if args.from_run:
        export_results(args.from_run, args.results_csv)
    print(json.dumps(summarize(read_rows(args.results_csv)), indent=2))


if __name__ == "__main__":
    main()
