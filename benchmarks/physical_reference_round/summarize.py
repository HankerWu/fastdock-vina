"""Recompute every rank, pool metric and the 2 x 2 search/scorer comparison."""

import argparse
import csv
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def table(rows, path):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def summarize(out):
    groups = defaultdict(list)
    for row in read(out / "poses.csv"):
        for c in ("rmsd", "mmff1", "mmff2", "native"):
            row[c] = float(row[c])
        for n in (1, 2):
            assert (
                abs(
                    row[f"mmff{n}"]
                    - sum(float(row[k]) for k in ("vdw", f"elec{n}", f"internal{n}"))
                )
                < 1e-8
            )
        groups[row["source"], row["target"], row["query"], row["receiver"]].append(row)
    ranks, dist = [], defaultdict(list)
    for (src, t, q, r), part in sorted(groups.items()):
        oracle = min(z["rmsd"] for z in part)
        for field in ("native", "mmff1", "mmff2"):
            order = sorted(part, key=lambda z: (z[field], z["id"]))
            z = order[0]
            metric = {
                "source": src,
                "target": t,
                "query": q,
                "receiver": r,
                "scorer": field,
                "n": len(part),
                "winner": z["id"],
                "first": z["rmsd"],
                "best3": min(z["rmsd"] for z in order[:3]),
                "best5": min(z["rmsd"] for z in order[:5]),
                "oracle": oracle,
                "regret": z["rmsd"] - oracle,
            }
            ranks.append(metric)
            dist[src, field].append(metric)
    table(ranks, out / "cells.csv")
    summary = []
    for (src, field), group in sorted(dist.items()):
        values = np.array([row["first"] for row in group])
        q1, med, q3, p90, p95 = np.percentile(values, [25, 50, 75, 90, 95])
        summary.append(
            dict(
                source=src,
                scorer=field,
                cells=len(group),
                poses=sum(z["n"] for z in group),
                mean=values.mean(),
                q1=q1,
                median=med,
                q3=q3,
                p90=p90,
                p95=p95,
                severe_gt5=int(sum(values > 5)),
                empty=0,
                **{
                    k: np.mean([z[k] for z in group])
                    for k in ("best3", "best5", "oracle", "regret")
                },
            )
        )
    table(summary, out / "summary.csv")
    ids = {
        (z["source"], z["target"], z["query"], z["receiver"], z["scorer"]): z
        for z in ranks
    }
    cross = []
    for _, t, q, r in sorted(k for k in groups if k[0] == "stable"):
        a, b, c, d = [
            ids[s, t, q, r, f]["first"]
            for s, f in (
                ("stable", "native"),
                ("stable", "mmff1"),
                ("candidate", "native"),
                ("candidate", "mmff1"),
            )
        ]
        cross.append(
            {
                "target": t,
                "query": q,
                "receiver": r,
                "stable_native": a,
                "stable_mmff": b,
                "candidate_native": c,
                "candidate_mmff": d,
                "interaction": (d - c) - (b - a),
            }
        )
    table(cross, out / "interaction.csv")
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    for row in summarize(parser.parse_args().output):
        print(row)
