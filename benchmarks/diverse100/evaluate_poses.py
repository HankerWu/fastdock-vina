"""Evaluate real published PDBQT pools in the fixed receiver frame; see METRICS.md."""

import argparse
from collections import defaultdict
import csv
from functools import lru_cache
from hashlib import sha256
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.spatial import cKDTree

KEYS = ("engine", "regime", "task_id", "seed")
BASELINES = ("official", "parent", "stable", "production", "pro")
METRICS = (
    "top1_A",
    "best3_A",
    "best5_A",
    "oracle_A",
    "top1_hit",
    "pool_hit",
    "severe_top1",
    "hard_clash_top1",
    "cpu_s",
    "wall_s",
    "peak_rss_kib",
)


def read(path):
    if path.suffix == ".jsonl":
        return [
            json.loads(line) for line in path.read_text().splitlines() if line.strip()
        ]
    if path.suffix == ".json":
        obj = json.loads(path.read_text())
        return obj if isinstance(obj, list) else obj["tasks"]
    with path.open() as src:
        return list(
            csv.DictReader(src, delimiter="\t" if path.suffix == ".tsv" else ",")
        )


def write(path, rows, fields=()):
    rows = list(rows)
    columns = list(dict.fromkeys([*fields, *(k for r in rows for k in r)]))
    with path.open("w", newline="") as out:
        writer = csv.DictWriter(out, columns, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def grouped(rows, keys):
    groups = defaultdict(list)
    for row in rows:
        groups[tuple(row[k] for k in keys)].append(row)
    return groups


def average(values):
    values = [v for v in values if v is not None]
    return float(np.mean(values)) if values else None


@lru_cache(256)
def receptor_tree(path):
    xyz = [
        tuple(float(line[p : p + 8]) for p in (30, 38, 46))
        for line in path.read_text().splitlines()
        if line.startswith(("ATOM  ", "HETATM"))
        and line.split()[-1] not in {"H", "HS", "HD"}
    ]
    if not xyz:
        raise ValueError(f"No heavy atoms in receptor {path}")
    return cKDTree(xyz)


@lru_cache(1024)
def references(path):
    obj = json.loads(path.read_text())
    serials = list(map(int, obj["serials"]))
    xyz = np.asarray(obj["references"], dtype=float)
    if (
        not serials
        or len(set(serials)) != len(serials)
        or xyz.ndim != 3
        or xyz.shape[1:] != (len(serials), 3)
        or not len(xyz)
        or not np.isfinite(xyz).all()
    ):
        raise ValueError(f"Invalid graph mapping in {path}")
    return serials, xyz


def models(path, serials):
    rank, atoms, score = 0, None, None
    expected = set(serials)
    for line in path.read_text().splitlines():
        if line.startswith("MODEL "):
            if atoms is not None or int(line.split()[1]) != rank + 1:
                raise ValueError(f"Malformed model sequence in {path}")
            rank += 1
            atoms, score = {}, None
        elif line.startswith("REMARK VINA RESULT:") and atoms is not None:
            if score is not None:
                raise ValueError(f"Duplicate printed score in {path}")
            score = float(line.split()[3])
        elif line.startswith(("ATOM  ", "HETATM")) and atoms is not None:
            # Vina macrocycle G0–G3 are ring-closure pseudoatoms. Their CG partners are real carbons.
            if line.split()[-1] in {"HD", "HS", "H", "G0", "G1", "G2", "G3"}:
                continue
            serial = int(line[6:11])
            if serial in atoms:
                raise ValueError(f"Duplicate heavy-atom serial in {path}")
            atoms[serial] = tuple(float(line[p : p + 8]) for p in (30, 38, 46))
        elif line == "ENDMDL":
            if (
                atoms is None
                or score is None
                or not np.isfinite(score)
                or set(atoms) != expected
            ):
                raise ValueError(
                    f"Invalid heavy-atom set or energy in {path}, rank {rank}"
                )
            xyz = np.array([atoms[s] for s in serials])
            if not np.isfinite(xyz).all():
                raise ValueError(f"Nonfinite coordinates in {path}")
            yield rank, score, xyz
            atoms = None
    if atoms is not None or not rank:
        raise ValueError(f"Incomplete PDBQT models in {path}")


def evaluate_row(run, task, data, root, mapped_rmsd):
    cell = {k: run[k] for k in KEYS}
    cell.update({k: task[k] for k in ("target", "family", "split", "task_type")})
    cell.update({k: run.get(k) for k in ("cpu_s", "wall_s", "peak_rss_kib", "status")})
    for k in ("hunt_evals", "second_evals", "explicit_evals"):
        cell[k] = run.get(k, (run.get("counters") or {}).get(k))
    for k in (
        "top1_A",
        "best3_A",
        "best5_A",
        "oracle_A",
        "regret_A",
        "severe_top1",
        "hard_clash_top1",
        "min_top1_contact_A",
    ):
        cell[k] = None
    cell.update(modes=0, top1_hit=0, pool_hit=0, outcome=run["status"])
    if run["status"] not in ("ok", "empty", "failed", "timeout"):
        raise ValueError(f"Unknown attempt status: {run['status']}")
    if run["status"] != "ok":
        return cell, []
    pose = root / run["pose"]
    if (
        run.get("pose_sha256")
        and sha256(pose.read_bytes()).hexdigest() != run["pose_sha256"]
    ):
        raise ValueError(f"Pose fingerprint mismatch: {pose}")
    serials, ref = references(data / task["reference"])
    tree = receptor_tree(data / task["receptor"])
    ranks = []
    for rank, score, xyz in models(pose, serials):
        ranks.append(
            {
                **{k: cell[k] for k in KEYS},
                "rank": rank,
                "score": score,
                "rmsd_A": float(mapped_rmsd(xyz, ref)),
                "nearest_receptor_heavy_A": float(tree.query(xyz)[0].min()),
            }
        )
    errors = [r["rmsd_A"] for r in ranks]
    top, oracle = errors[0], min(errors)
    nearest = ranks[0]["nearest_receptor_heavy_A"]
    cell.update(
        modes=len(errors),
        top1_A=top,
        best3_A=min(errors[:3]),
        best5_A=min(errors[:5]),
        oracle_A=oracle,
        regret_A=top - oracle,
        top1_hit=int(top <= 2),
        pool_hit=int(oracle <= 2),
        severe_top1=int(top > 5),
        hard_clash_top1=int(nearest < 1),
        min_top1_contact_A=nearest,
        outcome=(
            "top1_hit" if top <= 2 else "ranking_miss" if oracle <= 2 else "pool_miss"
        ),
    )
    return cell, ranks


def summaries(cells):
    result, strata = [], ("split", "task_type", "engine", "regime")
    for group, rows in grouped(cells, strata).items():
        header = dict(zip(strata, group))
        for key in (None, "family", "target"):
            partitions = grouped(rows, (key,)) if key else {("all",): rows}
            for (label,), subset in partitions.items():
                base = dict(
                    **header,
                    subgroup=key or "all",
                    value=label,
                    attempts=len(subset),
                    valid=sum(r["status"] == "ok" for r in subset),
                    targets=len({r["target"] for r in subset}),
                    families=len({r["family"] for r in subset}),
                )
                for outcome in (
                    "top1_hit",
                    "ranking_miss",
                    "pool_miss",
                    "empty",
                    "failed",
                    "timeout",
                ):
                    base["n_" + outcome] = sum(r["outcome"] == outcome for r in subset)
                row_values = {metric: [r[metric] for r in subset] for metric in METRICS}
                for metric in ("top1_A", "oracle_A"):
                    finite = [x for x in row_values[metric] if x is not None]
                    for p in (25, 50, 75, 90):
                        base[f"{metric}_p{p}"] = (
                            float(np.percentile(finite, p)) if finite else None
                        )
                for weight in ("sample", "target", "family"):
                    row = dict(base, weighting=weight)
                    for metric in METRICS:
                        target_avg = {
                            t: average(r[metric] for r in rr)
                            for t, rr in grouped(subset, ("family", "target")).items()
                        }
                        if weight == "sample":
                            vals = row_values[metric]
                        elif weight == "target":
                            vals = target_avg.values()
                        else:
                            clans = defaultdict(list)
                            for (family, _), mean in target_avg.items():
                                clans[family].append(mean)
                            vals = [average(v) for v in clans.values()]
                        row[metric] = average(vals)
                    result.append(row)
    return result


def compare(cells, baselines):
    pairs = []
    for key, group in grouped(cells, ("split", "task_type", "regime")).items():
        engines = {
            e: {(r["task_id"], r["seed"]): r for r in rows}
            for (e,), rows in grouped(group, ("engine",)).items()
        }
        for base in baselines:
            if base not in engines:
                continue
            ref = engines[base]
            for name, runs in engines.items():
                if name == base:
                    continue
                common = sorted(ref.keys() & runs.keys())
                if not common:
                    continue
                for metric in ("top1_A", "oracle_A", "top1_hit", "pool_hit", "cpu_s"):
                    blocks = defaultdict(list)
                    for pair in common:
                        r, s = runs[pair], ref[pair]
                        if r[metric] is not None and s[metric] is not None:
                            blocks[r["target"]].append(r[metric] - s[metric])
                    if not blocks:
                        continue
                    values = np.array([np.mean(blocks[k]) for k in sorted(blocks)])
                    n = len(values)
                    lo, hi = None, None
                    if n >= 2:
                        rng = np.random.default_rng(20261129)
                        means = rng.choice(values, (2000, n)).mean(axis=1)
                        lo, hi = map(float, np.percentile(means, [2.5, 97.5]))
                    pairs.append(
                        dict(
                            split=key[0],
                            task_type=key[1],
                            regime=key[2],
                            engine=name,
                            baseline=base,
                            metric=metric,
                            effect="engine_minus_baseline",
                            baseline_attempts=len(ref),
                            engine_attempts=len(runs),
                            common_attempts=len(common),
                            usable_pairs=sum(map(len, blocks.values())),
                            target_blocks=n,
                            mean_delta=float(values.mean()),
                            lo95=lo,
                            hi95=hi,
                        )
                    )
    return pairs


def frontier(cells):
    result = []
    for key, group in grouped(cells, ("split", "task_type", "regime")).items():
        roles = grouped(group, ("engine",))
        supports = [{(r["task_id"], r["seed"]) for r in rr} for rr in roles.values()]
        if any(s != supports[0] for s in supports) or any(
            r["status"] != "ok" or r["cpu_s"] is None for r in group
        ):
            continue
        avg = {}
        for (engine,), rows in roles.items():
            blocks = grouped(rows, ("target",)).values()
            avg[engine] = [
                average(average(r[m] for r in b) for b in blocks)
                for m in ("cpu_s", "top1_A")
            ]
        for engine, (cpu, rmsd) in avg.items():
            dominated = sorted(
                other
                for other, (c, v) in avg.items()
                if c <= cpu and v <= rmsd and (c < cpu or v < rmsd)
            )
            result.append(
                dict(
                    split=key[0],
                    task_type=key[1],
                    regime=key[2],
                    engine=engine,
                    cells=len(supports[0]),
                    target_equal_cpu_s=cpu,
                    target_equal_top1_A=rmsd,
                    nondominated=int(not dominated),
                    dominated_by="|".join(dominated),
                )
            )
    return result


def plot(cells, out):
    """Target-balanced ECDF among valid modes with a common task/seed support per engine."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    for regime in ("nominal", "native"):
        by_group = grouped(
            [r for r in cells if r["regime"] == regime], ("split", "task_type")
        )
        panels = []
        for label, group in sorted(by_group.items()):
            by_engine = grouped(group, ("engine",))
            shared = set.intersection(
                *[
                    {(r["task_id"], r["seed"]) for r in runs if r["status"] == "ok"}
                    for runs in by_engine.values()
                ]
            )
            if shared:
                panels.append((label, by_engine, shared))
        if not panels:
            continue
        cols = min(len(panels), 2)
        layout = math.ceil(len(panels) / cols)
        fig, axes = plt.subplots(
            layout, cols, squeeze=False, figsize=(6.4 * cols, 3.8 * layout)
        )
        for ax, (label, by_engine, support) in zip(axes.flat, panels):
            for (engine,), runs in sorted(by_engine.items()):
                selected = [r for r in runs if (r["task_id"], r["seed"]) in support]
                blocks = grouped(selected, ("target",))
                xw = sorted(
                    (r["top1_A"], 1 / len(blocks) / len(rs))
                    for rs in blocks.values()
                    for r in rs
                )
                x, w = zip(*xw)
                ax.step(
                    [0, *x],
                    [0, *np.cumsum(w)],
                    where="post",
                    label=engine,
                    lw=1.5,
                    alpha=0.8,
                )
            ax.axvline(2, lw=0.8, color="grey", linestyle=":")
            ax.set(
                title=" / ".join(label) + f" · {len(support)} common cells",
                xlabel="Top-1 receptor-frame RMSD (Å)",
                ylabel="Target-balanced cumulative fraction",
                xlim=(0, None),
                ylim=(0, 1.025),
            )
            ax.grid(axis="y", alpha=0.2)
        for ax in list(axes.flat)[len(panels) :]:
            ax.remove()
        artists = {}
        for ax in axes.flat[: len(panels)]:
            lines, labels = ax.get_legend_handles_labels()
            artists.update(zip(labels, lines))
        names = sorted(artists)
        fig.legend(
            [artists[n] for n in names],
            names,
            loc="lower center",
            ncol=min(4, len(names)),
            frameon=False,
            fontsize=8,
        )
        fig.tight_layout(
            rect=(0, 0.03 + 0.050 * math.ceil(len(names) / 4) / layout, 1, 1)
        )
        fig.savefig(out / f"top1_ecdf_{regime}.png", dpi=140)
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("tasks", "runs", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument(
        "--data",
        type=Path,
        help="base for reference/receptor paths; defaults to manifest parent",
    )
    parser.add_argument(
        "--raw", type=Path, help="base for pose paths; defaults to runs file parent"
    )
    parser.add_argument(
        "--benchmarks", type=Path, default=Path(__file__).resolve().parent.parent
    )
    parser.add_argument("--baselines", nargs="+", default=BASELINES)
    opts = parser.parse_args()
    sys.path.insert(0, str(opts.benchmarks / "receptor_linkage/aurora"))
    from pose_probe import mapped_rmsd

    tasks = read(opts.tasks)
    index = {r["task_id"]: r for r in tasks}
    if len(index) != len(tasks):
        raise ValueError("Duplicate frozen task identity")
    seen, cells, ranks = set(), [], []
    for run in read(opts.runs):
        k = tuple(run[f] for f in KEYS)
        if k in seen:
            raise ValueError(f"Duplicate attempt key in input: {k}")
        seen.add(k)
        cell, modes = evaluate_row(
            run,
            index[run["task_id"]],
            opts.data or opts.tasks.parent,
            opts.raw or opts.runs.parent,
            mapped_rmsd,
        )
        cells.append(cell)
        ranks.extend(modes)
    out = opts.output
    out.mkdir(parents=True, exist_ok=True)
    write(
        out / "ranks.csv",
        ranks,
        [*KEYS, "rank", "score", "rmsd_A", "nearest_receptor_heavy_A"],
    )
    write(out / "cells.csv", cells)
    write(out / "summary.csv", summaries(cells))
    write(out / "paired.csv", compare(cells, opts.baselines))
    write(out / "pareto.csv", frontier(cells))
    plans = sorted((opts.raw or opts.runs.parent).glob("plan-*.json"))
    if plans:
        planned = set()
        for path in plans:
            for task_id, engine, seed, regime, _ in json.loads(path.read_text()):
                planned.add((engine, regime, task_id, seed))
        if not seen <= planned:
            raise ValueError(
                "Unscheduled results found in supplied raw and plan collection"
            )
        schedule = []
        for (split, task_type, regime, engine), jobs in grouped(
            [
                dict(
                    engine=e,
                    regime=g,
                    split=index[t]["split"],
                    task_type=index[t]["task_type"],
                    completed=int((e, g, t, s) in seen),
                )
                for e, g, t, s in sorted(planned)
            ],
            ("split", "task_type", "regime", "engine"),
        ).items():
            n = sum(r["completed"] for r in jobs)
            schedule.append(
                dict(
                    split=split,
                    task_type=task_type,
                    regime=regime,
                    engine=engine,
                    planned=len(jobs),
                    executed=n,
                    pending=len(jobs) - n,
                )
            )
        write(out / "schedule.csv", schedule)
    plot(cells, out)
    seeds = []
    for k, rr in grouped(
        cells, ("split", "task_type", "regime", "engine", "target", "task_id")
    ).items():
        if len(rr) >= 2:
            vals = [r["top1_A"] for r in rr if r["top1_A"] is not None]
            seeds.append(
                dict(
                    zip(
                        ("split", "task_type", "regime", "engine", "target", "task_id"),
                        k,
                    ),
                    attempts=len(rr),
                    valid=len(vals),
                    seed_hits=sum(r["top1_hit"] for r in rr),
                    top1_span_A=(max(vals) - min(vals) if len(vals) >= 2 else None),
                )
            )
    write(
        out / "seed_sensitivity.csv",
        seeds,
        [
            "split",
            "task_type",
            "regime",
            "engine",
            "target",
            "task_id",
            "attempts",
            "valid",
            "seed_hits",
            "top1_span_A",
        ],
    )


if __name__ == "__main__":
    main()
