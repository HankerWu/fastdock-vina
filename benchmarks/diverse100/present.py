"""Generate compact cross-source tables and a descriptive diagram from measured cells."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ORDER = [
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
LABELS = [
    "AutoDock Vina 1.2.7",
    "Original FastDock",
    "Early Pro",
    "Smooth cutoff off",
    "Smooth cutoff on",
    "BFGS parent",
    "Accepted-point BFGS",
    "Production Pro",
    "Differential evolution",
    "Timed restart",
    "Persistent scout",
]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("analysis", type=Path)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    overview = pd.read_csv(a.analysis / "overview.csv.gz")
    contrasts = pd.read_csv(a.analysis / "contrasts.csv.gz")
    for regime in overview.regime.unique():
        allrows = overview[
            (overview.regime == regime)
            & (overview.field == "all")
            & (overview.weighting == "target")
        ]
        allrows.set_index("engine").loc[ORDER].to_csv(
            a.out / (regime + "_target_means.csv")
        )
    data = (
        overview[
            (overview.regime == "nominal")
            & (overview.field == "all")
            & (overview.weighting == "target")
        ]
        .set_index("engine")
        .loc[ORDER]
    )
    diff = contrasts[
        (contrasts.regime == "nominal")
        & (contrasts.field == "all")
        & (contrasts.metric == "top1_A")
        & (contrasts.baseline == "official")
    ].set_index("engine")
    fig, (left, right) = plt.subplots(
        1, 2, figsize=(11.2, 5.5), sharey=True, gridspec_kw={"width_ratios": [1.15, 1]}
    )
    yy = np.arange(len(ORDER))
    left.hlines(yy, data.oracle_A, data.top1_A, lw=2, color="#aabac3")
    left.scatter(
        data.oracle_A,
        yy,
        color="#268679",
        label="Best in returned pool",
        s=36,
        zorder=3,
    )
    left.scatter(data.top1_A, yy, color="#173e69", label="Rank 1", s=37, zorder=3)
    right.axvline(0, color="#677987", linestyle="--", linewidth=1)
    for y, e in enumerate(ORDER):
        if e == "official":
            right.scatter([0], [y], marker="s", color="#173e69", s=26)
            continue
        r = diff.loc[e]
        color = (
            "#247c79"
            if r.mean_delta < 0
            else "#a75037"
            if r.mean_delta > 0
            else "#536579"
        )
        right.errorbar(
            r.mean_delta,
            y,
            xerr=[[r.mean_delta - r.lo95], [r.hi95 - r.mean_delta]],
            fmt="o",
            color=color,
            capsize=3,
        )
    left.set_yticks(yy, LABELS)
    left.invert_yaxis()
    left.set_xlabel("Target-equal heavy-atom RMSD (Å)")
    right.set_xlabel("Difference in rank-1 RMSD vs official (Å)")
    left.set_title("Published structures", loc="left", weight="bold")
    right.set_title("Paired differences", loc="left", weight="bold")
    fig.suptitle(
        "100 human targets  ·  310 known-site docking tasks",
        x=0.02,
        ha="left",
        fontsize=15,
        weight="bold",
    )
    for ax in (left, right):
        ax.grid(axis="x", alpha=0.17)
        ax.spines[["right", "top", "left"]].set_visible(False)
        ax.tick_params(axis="y", length=0)
    left.legend(
        loc="lower center",
        bbox_to_anchor=(0.48, -0.26),
        ncol=2,
        frameon=False,
        fontsize=9,
    )
    fig.text(
        0.985,
        0.025,
        "Primary seed · nominal budget · 95% target bootstrap intervals",
        ha="right",
        size=9,
        color="#485666",
    )
    fig.subplots_adjust(left=0.21, right=0.98, top=0.88, bottom=0.2, wspace=0.12)
    fig.savefig(a.out / "nominal_comparison.png", dpi=150, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
