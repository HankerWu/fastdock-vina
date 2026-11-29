"""Join disjoint new same-assay series after checks on their independent score replays."""

import argparse
import csv
from collections import defaultdict
from decimal import Decimal
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from affinity_archive import analyze, paired_targets, report
from evaluate_poses import write


def pair_diagnostics(rows, pairs, out):
    scores = {
        (r["engine"], r["assay"], r["receptor"], r["compound"], r["seed"]): r["score"]
        for r in rows
    }
    seeds = sorted({r["seed"] for r in rows})
    credits = {}
    counts = defaultdict(lambda: [0, 0, 0])
    for p in pairs:
        if p["fold"] < 3:
            continue
        key = (p["engine"], p["assay"], p["receptor"])
        gaps = [
            scores[(*key, p["weaker"], seed)] - scores[(*key, p["stronger"], seed)]
            for seed in seeds
        ]
        i = 0 if min(gaps) > 0 else 1 if max(gaps) < 0 else 2
        counts[(p["target"], *key)][i] += 1
        credits[(*key, p["stronger"], p["weaker"])] = p["credit"]
    write(
        out / "seed_stability.csv",
        [
            dict(
                target=t,
                engine=e,
                assay=a,
                receptor=r,
                both_seeds_correct=v[0],
                both_wrong=v[1],
                mixed_or_tied=v[2],
            )
            for (t, e, a, r), v in sorted(counts.items())
        ],
    )
    change = defaultdict(lambda: [0, 0, 0])
    for (e, a, r, x, y), value in credits.items():
        for base in ("official", "parent", "stable"):
            if base == e or (base, a, r, x, y) not in credits:
                continue
            delta = value - credits[(base, a, r, x, y)]
            change[(e, base, a, r)][0 if delta > 0 else 1 if delta < 0 else 2] += 1
    write(
        out / "direction_changes.csv",
        [
            dict(
                engine=e,
                baseline=b,
                assay=a,
                receptor=r,
                improved=v[0],
                worse=v[1],
                same=v[2],
            )
            for (e, b, a, r), v in sorted(change.items())
        ],
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument(
        "sets",
        nargs="+",
        type=Path,
        help="results directories written by new_panel/panel.py analyze",
    )
    a = p.parse_args()
    rows = []
    seen = set()
    for folder in a.sets:
        with (folder / "scores.csv").open() as f:
            for row in csv.DictReader(f):
                ident = tuple(
                    row[k]
                    for k in (
                        "assay",
                        "endpoint",
                        "receptor",
                        "compound",
                        "engine",
                        "seed",
                    )
                )
                if ident in seen:
                    raise ValueError("Duplicate run " + str(ident))
                seen.add(ident)
                row["score"] = Decimal(row["score"])
                for k in ("cpu_s", "wall_s"):
                    row[k] = float(row[k])
                row["peak_rss_kib"] = int(row["peak_rss_kib"])
                rows.append(row)
    supports = defaultdict(set)
    for r in rows:
        supports[r["engine"]].add((r["assay"], r["compound"], r["receptor"], r["seed"]))
    if len({frozenset(x) for x in supports.values()}) != 1:
        raise ValueError("Cannot aggregate nonpaired engine supports")
    grades, pairs = analyze(rows)
    summaries, targets = report(grades, rows)
    a.out.mkdir(exist_ok=True, parents=True)
    pair_diagnostics(rows, pairs, a.out)
    write(a.out / "strata.csv", grades)
    write(a.out / "summary.csv", summaries)
    write(a.out / "paired.csv", paired_targets(summaries, targets))


if __name__ == "__main__":
    main()
