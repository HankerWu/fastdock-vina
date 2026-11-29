"""Plot the two distinct fixed-target seed strata from their complete free-search cells."""

import csv
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
SEARCH = HERE.parent / "rebaseline_search"


def main():
    fig, axes = plt.subplots(2, 2, figsize=(9, 6.6), sharex=True, sharey=True)
    series = (
        ("official", "Official Vina / FastDock parent", "#263a56"),
        ("stable", "Deployed Pro", "#bb5a3c"),
        ("candidate", "Research candidate", "#087e78"),
    )
    for col, (path, label) in enumerate(
        [
            (SEARCH / "comparison/cells.csv", "Two historical seeds · 20 cells"),
            (
                SEARCH / "seeds/comparison/cells.csv",
                "Eight additional seeds · 80 cells",
            ),
        ]
    ):
        with path.open() as f:
            rows = [r for r in csv.DictReader(f) if r["cohort"] == "reciprocal"]
        for i, (key, ylabel) in enumerate(
            [("first", "Top-1"), ("best", "Published-pool oracle")]
        ):
            ax = axes[i, col]

            def values(arm):
                return np.sort(
                    [
                        float(r[key])
                        for r in rows
                        if r["arm"] == arm and r["status"] == "ok"
                    ]
                )

            assert np.array_equal(values("official"), values("parent"))
            for arm, name, color in series:
                x = values(arm)
                ax.step(
                    [0, *x, 20],
                    [0, *(np.arange(1, len(x) + 1) / len(x)), 1.0],
                    where="post",
                    lw=1.9,
                    color=color,
                    label=name,
                )
            if not i:
                ax.set_title(label, fontsize=11, loc="left", pad=9)
            if not col:
                ax.set_ylabel(ylabel + "\nCumulative fraction")
            if i:
                ax.set_xlabel("Symmetry-corrected heavy-atom RMSD (Å)")
            ax.set(xlim=(0, 20), ylim=(0, 1.025), xticks=[0, 5, 10, 15, 20])
            ax.grid(axis="y", alpha=0.19)
            ax.spines[["top", "right"]].set_visible(False)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", frameon=False, ncol=3, fontsize=9)
    fig.suptitle(
        "Reciprocal docking on the same five targets", fontsize=15, x=0.092, ha="left"
    )
    fig.tight_layout(rect=[0, 0.055, 1, 0.95])
    fig.savefig(HERE / "pose_distributions.png", dpi=160, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
