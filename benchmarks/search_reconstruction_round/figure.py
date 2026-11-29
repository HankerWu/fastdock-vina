"""Draw the historical reciprocal ECDF and the observed default population trajectories."""
from collections import defaultdict
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np

HERE = Path(__file__).resolve().parent
FLOOR = 1e-12


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def reciprocal_curves():
    hist = read(HERE.parent / "rebaseline_search/seeds/comparison/cells.csv")
    data = {role: [r for r in hist if r["arm"] == role] for role in ("official", "parent", "stable")}
    data["de"] = read(HERE / "eight/cells.csv")
    data["redraw"] = read(HERE / "redraw/cells.csv")
    keyed = {}
    for role, rows in data.items():
        assert len(rows) == 80 and all(r["status"] == "ok" for r in rows)
        keyed[role] = {(r["query"], r["receiver"], r["seed"]): float(r["first"]) for r in rows}
    assert len(keyed["official"]) == 80 and all(set(v) == set(keyed["official"]) for v in keyed.values())
    assert keyed["official"] == keyed["parent"]
    return {key: np.sort(list(vals.values())) for key, vals in keyed.items()}


def trajectories():
    times = defaultdict(dict)
    for r in read(HERE / "spread/checkpoints.csv"):
        if r["key"].startswith("default-"):
            times[(r["key"], r["worker"])][int(r["proposals"])] = float(r["diameter"])
    assert len(times) == 40 and len({k for k, worker in times}) == 5
    return times


def draw(output):
    plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Sans", "axes.spines.top": False,
                         "axes.spines.right": False, "axes.labelcolor": "#263543",
                         "xtick.color": "#40505e", "ytick.color": "#40505e",
                         "axes.edgecolor": "#94a0a8", "savefig.facecolor": "white"})
    fig, (left, right) = plt.subplots(1, 2, figsize=(9, 3.85), layout="constrained")
    colors = {"de": "#007b69", "official": "#21558b", "redraw": "#dc8224", "stable": "#78717e"}
    labels = {"de": "Differential evolution", "official": "Official Vina / FastDock",
              "redraw": "Uniform redraw", "stable": "Production Pro"}
    curves = reciprocal_curves()
    lo, hi = 0, max(x.max() for x in curves.values()) * 1.01
    for role in ("de", "official", "redraw", "stable"):
        x = curves[role]
        left.step(np.r_[lo, x, hi], np.r_[0, np.arange(1, len(x) + 1) / len(x), 1], where="post",
                  color=colors[role], label=labels[role], lw=1.9 if role == "de" else 1.45)
    left.set(xlim=(lo, hi), ylim=(0, 1.013), xlabel="Published Top-1 heavy-atom RMSD (Å)",
             ylabel="Fraction of reciprocal docking cells")
    left.yaxis.set_major_formatter(PercentFormatter(1))
    left.legend(loc="lower right", frameon=False, fontsize=8, handlelength=1.9)
    left.set_title("A   Pose error across 80 paired cells", loc="left", fontweight="bold", fontsize=11, pad=10)

    traces = trajectories()
    for values in traces.values():
        steps = sorted(values)
        y = np.maximum([values[t] for t in steps], FLOOR)
        right.plot(steps, y, color="#498b83", alpha=0.20, lw=0.78, zorder=2)
        right.scatter(steps[-1], y[-1], color="#367e75", alpha=0.45, s=8, zorder=3)
    common = sorted(set.intersection(*(set(v) for v in traces.values())))
    middle = [max(FLOOR, np.median([q[t] for q in traces.values()])) for t in common]
    right.plot(common, middle, color="#004e48", lw=2.1, label="Median at shared checkpoints", zorder=4)
    right.set(xscale="log", yscale="log", xlim=(6, 45000), ylim=(FLOOR / 3, 80),
              xlabel="Cumulative proposals per trajectory",
              ylabel="Largest pairwise population RMSD (Å)")
    right.set_xticks([8, 32, 128, 512, 2048, 8192, 32768], ["8", "32", "128", "512", "2k", "8k", "32k"])
    right.set_yticks([1e-12, 1e-9, 1e-6, 1e-3, 1, 10],
                     [r"$\leq 10^{-12}$", r"$10^{-9}$", r"$10^{-6}$", r"$10^{-3}$", "1", "10"])
    right.minorticks_off()
    right.set_title("B   Population spread in 40 default trajectories", loc="left", fontweight="bold", fontsize=11, pad=10)
    right.legend(loc="upper right", frameon=False, fontsize=7.7, bbox_to_anchor=(1, .86), handlelength=1.4)
    for ax in (left, right):
        ax.set_axisbelow(True)
        ax.grid(axis="y", lw=0.6, color="#dce2e5")
        ax.tick_params(length=3.5, width=0.7)
    fig.savefig(output, dpi=230, bbox_inches="tight", pad_inches=.10)
    plt.close(fig)


if __name__ == "__main__":
    draw(HERE / "search_geometry.png")
