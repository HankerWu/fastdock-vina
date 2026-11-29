"""Join certified upstream counts to nine native Pro profiles on the same structural tasks."""

import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path
from statistics import mean, median

fields = ("hunt_evals", "second_evals", "explicit_evals")


def main(stock, certification, manifest, out, regime="nominal", seed=410017):
    with certification.open() as f:
        external = {
            r["key"]: r for r in csv.DictReader(f) if r["status"] == "certified"
        }
    with manifest.open() as f:
        tasks = {r["task_id"]: r for r in csv.DictReader(f)}
    arms = defaultdict(list)
    for p in stock.glob("jobs/*/*/receipt.json"):
        r = json.loads(p.read_text())
        if r["regime"] != regime or r["seed"] != seed or r["task_id"] not in tasks:
            continue
        e = r["engine"]
        data = external.get(r["key"], {}) if e in ("official", "parent") else r
        counts = [
            int(data[k])
            for k in fields
            if data.get(k) is not None and data.get(k) != ""
        ]
        n = sum(counts) if len(counts) == len(fields) else None
        arms[e].append((r, counts, n, tasks[r["task_id"]]))
    rows = []
    for e, group in sorted(arms.items()):
        valid = [v for v in group if v[2] is not None and v[0]["status"] == "ok"]
        bytarget = defaultdict(list)
        for r, c, n, t in valid:
            bytarget[t["target"]].append(n)
        rows.append(
            {
                "engine": e,
                "native_jobs": len(group),
                "counted_jobs": len(valid),
                "counted_targets": len(bytarget),
                "mean_hunt_energy_gradient": mean(v[1][0] for v in valid)
                if valid
                else "",
                "mean_second_energy_gradient": mean(v[1][1] for v in valid)
                if valid
                else "",
                "mean_explicit_energy_gradient": mean(v[1][2] for v in valid)
                if valid
                else "",
                "cell_mean_total_energy_gradient": mean(v[2] for v in valid)
                if valid
                else "",
                "cell_median_total_energy_gradient": median(v[2] for v in valid)
                if valid
                else "",
                "target_equal_mean_total_energy_gradient": mean(
                    mean(x) for x in bytarget.values()
                )
                if valid
                else "",
                "cell_mean_stock_cpu_s": mean(v[0]["cpu_s"] for v in group),
                "cell_median_stock_cpu_s": median(v[0]["cpu_s"] for v in group),
            }
        )
    with out.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("stock", "certification", "manifest", "out"):
        p.add_argument(k, type=Path)
    p.add_argument("--regime", choices=("nominal", "native"), default="nominal")
    p.add_argument("--seed", type=int, default=410017)
    a = p.parse_args()
    main(a.stock, a.certification, a.manifest, a.out, a.regime, a.seed)
