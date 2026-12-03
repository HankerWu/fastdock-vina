#!/usr/bin/env python3
"""Plot seed-43 paired wall times and speedups for the public FastDock benchmark."""

import argparse
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator, NullLocator

from summarize_target_benchmark import DEFAULT_CSV, read_rows, summarize


OUTPUT = Path(__file__).resolve().parents[1] / "docs/figures"
INK = "#172b3d"
MUTED = "#4c6276"
GRID = "#dfe7ee"
POINTS = "#2469a7"
ACCENT = "#05766e"


def plot(rows, output):
    summary = summarize(rows)
    official = [float(row["official_wall_s"]) for row in rows]
    fastdock = [float(row["fastdock_wall_s"]) for row in rows]
    ratios = sorted(ref / trial for ref, trial in zip(official, fastdock))
    count = len(ratios)
    midpoint = summary["wall_geomean_speedup"]
    lower, upper = summary["wall_ci95"]

    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10, "text.color": INK,
        "axes.labelcolor": INK, "axes.titleweight": "semibold",
        "xtick.color": MUTED, "ytick.color": MUTED,
        "svg.hashsalt": "fastdock-vina-target100", "svg.fonttype": "none",
    })

    fig = plt.figure(figsize=(10.8, 4.65))
    left = fig.add_axes([0.085, 0.17, 0.275, 0.57])
    right = fig.add_axes([0.485, 0.17, 0.485, 0.57])
    fig.text(0.085, 0.929, "FastDock vs. AutoDock Vina 1.2.7", fontsize=23, weight="bold")
    fig.text(0.085, 0.857, f"{count} human proteins · Vina scoring · 4 threads · seed {rows[0]['seed']}",
             fontsize=11, color=MUTED)

    for axis in (left, right):
        axis.set_axisbelow(True)
        axis.grid(axis="y", color=GRID, linewidth=0.75)
        axis.tick_params(length=0, pad=6)
        for spine in axis.spines.values():
            spine.set_visible(False)

    min_time = min(min(official), min(fastdock)) * 0.85
    max_time = max(max(official), max(fastdock)) * 1.20
    left.set(xscale="log", yscale="log", xlim=(min_time, max_time), ylim=(min_time, max_time),
             xlabel="AutoDock Vina wall time (s)", ylabel="FastDock wall time (s)")
    left.set_aspect("equal", adjustable="box", anchor="W")
    left.set_title("Paired wall times", loc="left", pad=10, fontsize=13)
    ticks = [v for v in (0.5, 1, 2, 5, 10, 20, 40, 80) if min_time <= v <= max_time]
    left.set_xticks(ticks, [f"{v:g}" for v in ticks])
    left.set_yticks(ticks, [f"{v:g}" for v in ticks])
    left.xaxis.set_minor_locator(NullLocator())
    left.yaxis.set_minor_locator(NullLocator())
    left.plot([min_time, max_time], [min_time, max_time], "--", color=MUTED, lw=1, alpha=0.72)
    left.scatter(official, fastdock, color=POINTS, s=25, alpha=0.73, linewidths=0, zorder=3)
    left.text(0.05, 0.94, "Equal wall time", transform=left.transAxes, va="top", color=MUTED)

    right.set(xlim=(-2, count + 3), ylim=(0.9, math.ceil(max(ratios) * 2) / 2 + 0.15),
              xlabel="Target rank by speedup", ylabel="Wall-clock speedup (×)")
    right.set_title("Speedup across targets", loc="left", pad=10, fontsize=13)
    right.yaxis.set_major_locator(MultipleLocator(0.5))
    right.set_xticks([1, count // 4, count // 2, 3 * count // 4, count])
    right.axhline(1, color=MUTED, linestyle="--", linewidth=1, alpha=0.72)
    right.axhspan(lower, upper, color=ACCENT, alpha=0.14, label="95% bootstrap interval")
    right.axhline(midpoint, color=ACCENT, linewidth=1.7, label=f"{midpoint:.3f}× geometric mean")
    right.plot(range(1, count + 1), ratios, linestyle="none", marker=".", markersize=5.4,
               color=POINTS, zorder=3)
    handles, labels = right.get_legend_handles_labels()
    right.legend(handles[::-1], labels[::-1], loc="upper left", frameon=False,
                 labelcolor=INK, fontsize=9, handlelength=1.8, borderaxespad=0.2)

    output.mkdir(parents=True, exist_ok=True)
    fig.savefig(output / "speedup-summary.png", dpi=170, facecolor="white")
    svg = output / "speedup-summary.svg"
    fig.savefig(svg, facecolor="white", metadata={"Date": None})
    svg.write_text("".join(line.rstrip() + "\n" for line in svg.read_text().splitlines()))
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-csv", type=Path, default=DEFAULT_CSV)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT)
    args = parser.parse_args()
    plot(read_rows(args.results_csv), args.output_dir)


if __name__ == "__main__":
    main()
