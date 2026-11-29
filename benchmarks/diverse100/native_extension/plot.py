"""Plot the common-support primary CPU/accuracy frontier from replayed results."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import pandas as pd

NAMES = {
    "official": "Official Vina",
    "parent": "FastDock parent",
    "stable": "Production Pro",
    "de": "Original DE",
    "blind": "Blind restart",
    "scout": "Persistent exploration",
    "early": "Early Pro",
    "smooth_off": "Smooth off",
    "smooth": "Smooth on",
    "bfgs_pre": "BFGS before",
    "bfgs": "BFGS after",
}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("results", type=Path)
    a = p.parse_args()
    table = pd.read_csv(a.results / "frontier.csv.gz").query("seed == 410017")
    if (
        set(table.regime) != {"nominal", "native"}
        or set(table.engine) != set(NAMES)
        or len(table) != 22
    ):
        raise ValueError(
            "Expected 11 profiles on common successful primary support at both budgets"
        )
    fig, ax = plt.subplots(figsize=(8.3, 4.8), layout="constrained")
    colors = plt.get_cmap("tab20").colors
    handles = []
    for i, (e, name) in enumerate(NAMES.items()):
        g = table[table.engine == e].set_index("regime").loc[["nominal", "native"]]
        color = colors[(i * 2) % 20] if i < 10 else "#484848"
        ax.plot(g.cpu_s, g.top1_A, alpha=0.65, color=color, lw=1)
        for regime, point in g.iterrows():
            ax.scatter(
                point.cpu_s,
                point.top1_A,
                s=42,
                facecolors=color if regime == "native" else "white",
                marker="o" if regime == "native" else "s",
                edgecolors=color,
                zorder=3,
            )
        handles.append(Line2D([], [], color=color, lw=2, label=name))
    front = table[table.nondominated == 1].sort_values("cpu_s")
    ax.plot(front.cpu_s, front.top1_A, ls="--", color="#252525", lw=1, zorder=1)
    ax.set_xscale("log")
    ax.set_xlabel("Measured CPU seconds per task (log scale)")
    ax.set_ylabel("Top-ranked heavy-atom RMSD (Å)")
    row = table.iloc[0]
    ax.set_title(
        f"Native defaults and low nominal budget on identical inputs\n"
        f"Primary seed · {int(row.tasks)} complete tasks · {int(row.targets)} targets",
        loc="left",
    )
    handles.extend(
        [
            Line2D(
                [], [], lw=0, marker="s", mec="black", mfc="white", label="Low nominal"
            ),
            Line2D([], [], lw=0, marker="o", color="black", label="Native defaults"),
            Line2D([], [], lw=1, ls="--", color="black", label="Nondominated"),
        ]
    )
    ax.legend(
        handles=handles,
        loc="center left",
        bbox_to_anchor=(1.0, 0.49),
        frameon=False,
        fontsize=8,
    )
    ax.grid(axis="both", alpha=0.17)
    for side in ["right", "top"]:
        ax.spines[side].set_visible(False)
    fig.savefig(a.results / "frontier.png", dpi=120)
    plt.close(fig)


if __name__ == "__main__":
    main()
