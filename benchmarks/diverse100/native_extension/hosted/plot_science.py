"""Plot paired budget effects and separate same-host-cohort native frontiers."""

import argparse
import gzip
import hashlib
import json
import math
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, LogLocator
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
sys.path.insert(0, str(HERE.parent))
from plot import NAMES

SEED = 410017
RESAMPLES = 2000
BOOTSTRAP_SEED = 20261129
PROFILES = (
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
)
LABELS = {
    "bfgs_pre": "Before BFGS fix",
    "bfgs": "After BFGS fix",
    **{e: n for e, n in NAMES.items() if e not in ("bfgs_pre", "bfgs")},
}
COLORS = dict(
    zip(
        PROFILES,
        [
            "#243748",
            "#647986",
            "#92a6b4",
            "#bf9980",
            "#b25b44",
            "#b59337",
            "#8e7321",
            "#286b58",
            "#2877a1",
            "#7b49a1",
            "#cb7e31",
        ],
    )
)


def budget_summary(science, nominal):
    inv = pd.read_csv(science / "inventory.csv.gz").query("seed == @SEED")
    attempts = pd.read_csv(science / "attempts.csv.gz")
    first = inv[inv.primary_attempt.notna()].merge(
        attempts.query("phase == 'matrix'"),
        left_on="primary_attempt",
        right_on="attempt",
        suffixes=("_plan", ""),
        validate="one_to_one",
    )
    cols = ["task_id", "target", "engine", "top1_A", "oracle_A"]
    # Check all identity fields used below; first-attempt source choice is fixed by the merger.
    for field in ("task_id", "target", "engine", "seed", "key"):
        if not first[field].equals(first[field + "_plan"]):
            raise ValueError("Inconsistent first-attempt mapping: " + field)
    first_ok = first[first.status.eq("ok") & first.outcomes_agree.eq(True)].dropna(
        subset=["top1_A", "oracle_A"]
    )
    old = (
        pd.read_csv(nominal)
        .query("seed == @SEED and regime == 'nominal' and status == 'ok'")
        .dropna(subset=["top1_A", "oracle_A"])
    )
    pair = first_ok[cols].merge(
        old[cols],
        on=["task_id", "target", "engine"],
        suffixes=("_native", "_nominal"),
        validate="one_to_one",
    )
    sets = pair.groupby("task_id").engine.agg(frozenset)
    common = sets[sets == frozenset(PROFILES)].index
    pair = pair[pair.task_id.isin(common)].copy()
    if pair.empty:
        raise ValueError("No all-profile paired, successful and concordant task")
    for metric in ("top1_A", "oracle_A"):
        pair[metric] = pair[metric + "_native"] - pair[metric + "_nominal"]
    sizes = dict(
        registered_tasks=inv.task_id.nunique(),
        common_tasks=pair.task_id.nunique(),
        common_targets=pair.target.nunique(),
        failed_native_tasks=first.loc[first.status.ne("ok"), "task_id"].nunique(),
        discordant_tasks=first.loc[first.outcomes_agree.eq(False), "task_id"].nunique(),
    )
    rows = []
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    draw = rng.integers(
        0, sizes["common_targets"], (RESAMPLES, sizes["common_targets"])
    )
    for metric in ("top1_A", "oracle_A"):
        for e in PROFILES:
            g = (
                pair[pair.engine == e]
                .groupby("target")
                .mean(numeric_only=True)
                .sort_index()
            )
            d = g[metric].to_numpy()
            lo, hi = np.quantile(d[draw].mean(axis=1), [0.025, 0.975])
            rows.append(
                dict(
                    engine=e,
                    metric=metric,
                    tasks=len(common),
                    targets=len(g),
                    native_mean=g[metric + "_native"].mean(),
                    nominal_mean=g[metric + "_nominal"].mean(),
                    native_minus_nominal=d.mean(),
                    lo95=lo,
                    hi95=hi,
                )
            )
    return pd.DataFrame(rows), sizes, attempts


def forest(table, sizes, out):
    fig, axes = plt.subplots(1, 2, figsize=(9.0, 5.4), sharey=True)
    fig.subplots_adjust(left=0.22, right=0.97, bottom=0.16, top=0.77, wspace=0.15)
    fig.text(
        0.045,
        0.948,
        "Effect of native defaults on pose error",
        fontsize=17,
        weight="semibold",
    )
    fig.text(
        0.045,
        0.89,
        f"{sizes['common_tasks']} common tasks  ·  {sizes['common_targets']} targets  ·  11 profiles  ·  primary seed {SEED}",
        fontsize=10,
    )
    lo = min(0, table.lo95.min())
    hi = max(0, table.hi95.max())
    pad = max((hi - lo) * 0.065, 0.12)
    for ax, (metric, title, color) in zip(
        axes,
        [
            ("top1_A", "Top-ranked pose", "#246b8a"),
            ("oracle_A", "Best pose in returned pool", "#a95538"),
        ],
    ):
        g = table[table.metric == metric].set_index("engine").loc[list(PROFILES)]
        y = np.arange(len(PROFILES))[::-1]
        for yi in y[::2]:
            ax.axhspan(yi - 0.46, yi + 0.46, color="#f1f4f5", lw=0, zorder=0)
        ax.axvline(0, color="#47535c", lw=0.85, linestyle="--")
        ax.errorbar(
            g.native_minus_nominal,
            y,
            xerr=[g.native_minus_nominal - g.lo95, g.hi95 - g.native_minus_nominal],
            color=color,
            fmt="o",
            ms=5.4,
            lw=1.65,
            capsize=2.8,
        )
        ax.set_yticks(y, labels=[LABELS[e] for e in PROFILES])
        ax.set_ylim(-0.8, len(y) - 0.18)
        ax.set_xlim(lo - pad, hi + pad)
        ax.set_title(title, loc="left", fontsize=12, weight="semibold")
        ax.grid(axis="x", alpha=0.15)
        ax.tick_params(axis="y", length=0)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.set_xlabel("Native − low nominal RMSD (Å)", fontsize=10)
    fig.text(
        0.045,
        0.031,
        "Lower values favor native defaults. Intervals are 95% paired target-bootstrap intervals (2,000 draws).",
        fontsize=8.8,
        color="#414a50",
    )
    fig.savefig(out / "paired_budget_errors.png", dpi=145)
    plt.close(fig)


def native_frontiers(science, attempts, out):
    table = (
        pd.read_csv(science / "host_frontiers.csv.gz")
        .query("dimension == 'cohort' and phase == 'matrix' and seed == @SEED")
        .copy()
    )
    if table.empty:
        raise ValueError("Missing matrix host cohorts")
    mapping = (
        attempts.query("phase == 'matrix'").groupby("instance").cohort.first().to_dict()
    )
    cpus = {}
    with gzip.open(science / "receipts.jsonl.gz", "rt") as f:
        for line in f:
            record = json.loads(line)
            if record["phase"] == "matrix":
                host = record["receipt"]["host"]
                cpus[mapping[record["instance"]]] = host.get("cpu", "CPU unspecified")
    groups = sorted(
        table.groupby("host_pool"),
        key=lambda item: (
            not item[0].startswith("local:"),
            -item[1].common_success.iloc[0],
            item[0],
        ),
    )
    n = sum(int(g.common_success.iloc[0]) > 0 for _, g in groups)
    zero = len(groups) - n
    cols = min(2, max(1, n))
    rows = math.ceil(n / cols)
    note_height = (0.55 + 0.20 * zero) if zero else 0
    fig = plt.figure(
        figsize=(max(7.6, 4.45 * cols + 1.2), 3.18 * rows + 1.52 + note_height),
        layout="constrained",
    )
    heights = [1] * rows + ([note_height / 3.18] if zero else [])
    gs = fig.add_gridspec(len(heights), cols, height_ratios=heights)
    position = 0
    zero_lines = []
    fig.suptitle(
        "Native CPU–accuracy frontiers\n"
        f"Primary seed {SEED}  ·  within-cohort comparisons only",
        fontsize=13.5,
        weight="semibold",
    )
    markers = {
        e: m
        for e, m in zip(
            PROFILES, ["s", "D", "*", "P", "X", "^", "v", "o", "h", "p", "<"]
        )
    }
    for cohort, g in groups:
        provider, identifier = cohort.split(":", 1)
        provider = {"local": "Local", "github_actions": "GitHub Actions"}.get(
            provider, provider
        )
        count = int(g.common_success.iloc[0])
        targets = int(g.common_targets.iloc[0])
        attempted = int(g.common_attempted.iloc[0])
        cpu = (
            cpus[cohort]
            .replace("(R)", "")
            .replace("(TM)", "")
            .replace(" Processor", "")
        )
        if count == 0:
            zero_lines.append(
                f"{provider} · {identifier[:6]} · {cpu}:  0 of {attempted} all-profile tasks successful"
            )
            continue
        row, col = divmod(position, cols)
        slot = gs[row, :] if position == n - 1 and cols == 2 and n % 2 else gs[row, col]
        ax = fig.add_subplot(slot)
        position += 1
        title = f"{provider} · {identifier[:6]}  |  {count}/{attempted} tasks valid, {targets} targets\n{cpu}"
        ax.set_title(title, loc="left", fontsize=9.2)
        if set(g.engine) != set(PROFILES) or g.engine.duplicated().any():
            raise ValueError("Incomplete per-cohort frontier")
        front = g[g.cpu_s_pareto.eq(True)].sort_values("cpu_s")
        ax.plot(front.cpu_s, front.top1_A, "--", lw=1, color="#454c51", zorder=1)
        for _, r in g.iterrows():
            ax.scatter(
                r.cpu_s,
                r.top1_A,
                s=45,
                marker=markers[r.engine],
                facecolors=COLORS[r.engine],
                edgecolors="white",
                linewidth=0.5,
                zorder=2,
            )
        ax.set_xscale("log")
        ax.xaxis.set_major_locator(LogLocator(base=10, subs=(1, 2, 5), numticks=12))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, pos: f"{x:g}"))
        ax.set_xlabel("CPU seconds per task (log scale)", fontsize=8.5)
        ax.set_ylabel("Top-ranked RMSD (Å)", fontsize=8.5)
        ax.grid(alpha=0.17)
        ax.spines[["top", "right"]].set_visible(False)
    if zero_lines:
        note = fig.add_subplot(gs[-1, :])
        note.axis("off")
        note.text(
            0.005,
            0.91,
            "Cohorts without a common successful task",
            ha="left",
            va="top",
            fontsize=9.2,
            weight="semibold",
        )
        note.text(
            0.005,
            0.91 - 0.31 / max(1, zero / 2),
            "\n".join(zero_lines),
            ha="left",
            va="top",
            fontsize=8.2,
            color="#485258",
            linespacing=1.4,
        )
    handles = [
        Line2D(
            [],
            [],
            marker=markers[e],
            color=COLORS[e],
            lw=0,
            label=LABELS[e],
            markersize=5.7,
        )
        for e in PROFILES
    ]
    handles.append(Line2D([], [], color="#454c51", ls="--", lw=1, label="Nondominated"))
    fig.legend(
        handles=handles,
        loc="outside lower center",
        ncols=min(4, cols * 2 + 1),
        frameon=False,
        fontsize=8,
    )
    fig.savefig(out / "native_host_frontiers.png", dpi=125)
    plt.close(fig)
    table["cpu_model"] = table.host_pool.map(cpus)
    return table


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("science", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument(
        "--nominal", type=Path, default=BASE / "structural/results/cells.csv.gz"
    )
    a = p.parse_args()
    a.output.mkdir(exist_ok=True, parents=True)
    summary, sizes, attempts = budget_summary(a.science, a.nominal)
    forest(summary, sizes, a.output)
    summary.to_csv(a.output / "paired_budget_errors.csv", index=False)
    native_frontiers(a.science, attempts, a.output).to_csv(
        a.output / "native_host_frontiers.csv", index=False
    )
    files = [
        a.nominal,
        *[
            a.science / name
            for name in (
                "inventory.csv.gz",
                "attempts.csv.gz",
                "host_frontiers.csv.gz",
                "receipts.jsonl.gz",
            )
        ],
    ]
    provenance = dict(
        software={
            "matplotlib": matplotlib.__version__,
            "numpy": np.__version__,
            "pandas": pd.__version__,
        },
        plotter_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        seed=SEED,
        bootstrap_seed=BOOTSTRAP_SEED,
        resamples=RESAMPLES,
        **sizes,
        sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files},
    )
    (a.output / "inputs.json").write_text(
        json.dumps(provenance, sort_keys=True, indent=2) + "\n"
    )
    print(json.dumps(sizes, sort_keys=True))


if __name__ == "__main__":
    main()
