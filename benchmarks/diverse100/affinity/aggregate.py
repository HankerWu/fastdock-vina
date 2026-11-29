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


def plot_assays(grades, dst):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    order = [
        "official",
        "parent",
        "early",
        "smooth_off",
        "smooth",
        "bfgs_pre",
        "bfgs",
        "stable",
        "de",
        "blind",
        "scout",
    ]
    roles = {
        "official": "Official Vina",
        "parent": "Original FastDock",
        "early": "Early Pro",
        "smooth_off": "Smooth cutoff off",
        "smooth": "Smooth cutoff on",
        "bfgs_pre": "Before BFGS correction",
        "bfgs": "With BFGS correction",
        "stable": "Production Pro",
        "de": "Differential evolution",
        "blind": "Timed blind restart",
        "scout": "Persistent local",
    }
    mapping = {(r["engine"], r["target"]): r for r in grades}
    es = [e for e in order if e in {r["engine"] for r in grades}]
    ts = sorted({r["target"] for r in grades})
    if not es or "official" not in es or not ts:
        return
    matrix = np.array(
        [
            [
                100
                * (
                    mapping[e, t]["ge3_accuracy"]
                    - mapping["official", t]["ge3_accuracy"]
                )
                for t in ts
            ]
            for e in es
        ]
    )
    m = max(1, float(np.max(np.abs(matrix))))
    fig, ax = plt.subplots(figsize=(6.8, 5.8))
    im = ax.imshow(matrix, cmap="RdBu", vmin=-m, vmax=m, aspect="auto")
    for i, e in enumerate(es):
        for j, t in enumerate(ts):
            r = mapping[e, t]
            ax.text(
                j,
                i,
                f"{r['ge3_credit']:g}/{r['ge3_pairs']}",
                ha="center",
                va="center",
                color="white" if abs(matrix[i, j]) > 0.64 * m else "black",
                fontsize=9,
            )
    ax.set_yticks(range(len(es)), [roles[e] for e in es], fontsize=9)
    ax.set_xticks(
        range(len(ts)),
        [t + " " + mapping["official", t]["endpoint"] for t in ts],
        fontsize=10,
    )
    ax.xaxis.tick_top()
    ax.tick_params(length=0)
    ax.set_title(
        "Ranking compound pairs separated at least threefold", fontsize=13, pad=21
    )
    for side in ax.spines.values():
        side.set_visible(False)
    cbar = fig.colorbar(im, ax=ax, orientation="horizontal", fraction=0.05, pad=0.06)
    cbar.set_label("Accuracy change from official Vina (percentage points)", fontsize=9)
    fig.tight_layout()
    fig.savefig(dst, dpi=155)
    plt.close(fig)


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
    plot_assays(grades, a.out / "assay_directions.png")
    write(a.out / "paired.csv", paired_targets(summaries, targets))


if __name__ == "__main__":
    main()
