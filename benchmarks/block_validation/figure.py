"""Plot every eight-seed regression cell and the observed two-by-two interaction."""

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
SEARCH = BENCH / "round_search_nov29"


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def values(path):
    rows = read(path)
    assert len(rows) == 80 and all(r["status"] == "ok" for r in rows)
    return sorted(float(r["first"]) for r in rows)


def draw():
    hist = BENCH / "rebaseline_search/seeds"
    fig, (left, right) = plt.subplots(
        1, 2, figsize=(10, 4.3), gridspec_kw={"width_ratios": [1.4, 1]}
    )
    assert values(hist / "official/cells.csv") == values(hist / "parent/cells.csv")
    arms = [
        ("Official / parent", hist / "parent/cells.csv", "#1f2937"),
        ("Entry production", hist / "stable/cells.csv", "#a74937"),
        ("Both blocks before minimization", hist / "candidate/cells.csv", "#4d75ac"),
        ("Input rigid pose, relaxed torsions", SEARCH / "eight/cells.csv", "#147563"),
    ]
    for label, path, color in arms:
        x = values(path)
        left.step(
            [0, *x],
            np.arange(81) / 80,
            where="post",
            label=label,
            color=color,
            linewidth=1.9,
        )
    left.set(
        xlim=(0, 19),
        ylim=(0, 1.02),
        xlabel="Top-1 symmetry-corrected RMSD (Å)",
        ylabel="Fraction of the 80 cells",
    )
    left.legend(loc="lower right", fontsize=7.5, frameon=False)
    left.set_title("Five targets, eight seeds", loc="left")
    labels = ["Both input", "Relax torsions", "Relax rigid pose", "Both relaxed"]
    roles = ["preimage", "internal", "rigid", "quenched"]
    f = {
        r["metric"]: r
        for r in read(SEARCH / "comparison/factor.csv")
        if r["target"] == "ALL" and r["panel"] == "eight_streams"
    }
    bottom = np.array([float(f["best"][r]) for r in roles])
    regret = np.array([float(f["regret"][r]) for r in roles])
    right.barh(labels, bottom, label="Pool oracle", color="#337c74", height=0.62)
    right.barh(
        labels,
        regret,
        left=bottom,
        label="Ranking regret",
        color="#dca969",
        height=0.62,
    )
    right.invert_yaxis()
    right.set(xlim=(0, 7.6), xlabel="Mean top-1 RMSD (Å)")
    right.set_title("Origin of the next mutation", loc="left")
    right.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, -0.30),
        ncol=2,
        frameon=False,
        fontsize=8,
    )
    for axis in [left, right]:
        axis.spines[["right", "top"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(HERE / "eight_seed.png", dpi=160, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    draw()
