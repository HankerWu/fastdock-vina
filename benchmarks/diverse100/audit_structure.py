"""Independently replay published coordinates, paired contrast estimates and counters."""

import argparse
import csv
import gzip
import hashlib
import json
import math
import re
import statistics
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

import numpy as np
from evaluate_poses import write

STAGES = ("hunt_evals", "second_evals", "explicit_evals")
MEASURES = (
    "top1_A",
    "best3_A",
    "best5_A",
    "oracle_A",
    "regret_A",
    "top1_hit",
    "pool_hit",
    "severe_top1",
    "hard_clash_top1",
    "cpu_s",
    "wall_s",
    "peak_rss_kib",
)
PAIR = ("top1_A", "oracle_A", "top1_hit", "pool_hit", "cpu_s")
BASELINES = ("official", "parent", "stable")
CONTROLS = (
    ("bfgs", "bfgs_pre"),
    ("smooth", "smooth_off"),
    ("de", "stable"),
    ("blind", "de"),
    ("scout", "blind"),
)


def rows(path):
    with gzip.open(path, "rt") if path.suffix == ".gz" else path.open() as stream:
        return list(csv.DictReader(stream))


def resolve(path):
    return path if path.is_file() else path.with_name(path.name + ".gz")


def number(x):
    return float(x) if x not in (None, "", "nan") else math.nan


def equal(x, y, key):
    if math.isnan(x) and math.isnan(y):
        return
    if not math.isclose(x, y, rel_tol=5e-11, abs_tol=1e-9):
        raise ValueError(f"{key}: obtained {x}, saved {y}")


def mean(values):
    vals = [x for x in values if math.isfinite(x)]
    return statistics.fmean(vals) if vals else math.nan


def hash_blob(blob):
    return hashlib.sha256(blob).hexdigest()


@lru_cache(1024)
def map_reference(path, sha):
    blob = path.read_bytes()
    if hash_blob(blob) != sha:
        raise ValueError(f"Reference fingerprint mismatch: {path}")
    obj = json.loads(blob)
    serials = obj["serials"]
    if len(set(serials)) != len(serials):
        raise ValueError(f"Duplicate serials in {path}")
    return serials, np.array(obj["references"])


@lru_cache(512)
def contact_tree(path, expected_hash):
    from scipy.spatial import KDTree

    blob = path.read_bytes()
    if hash_blob(blob) != expected_hash:
        raise ValueError(f"Receptor fingerprint mismatch: {path}")
    atoms = [
        tuple(float(line[i : i + 8]) for i in (30, 38, 46))
        for line in blob.splitlines()
        if line[:6].strip() in (b"ATOM", b"HETATM")
        and line.split()[-1] not in (b"H", b"HD", b"HS")
    ]
    return KDTree(atoms)


def rms_modes(data, serials, refs, tree):
    result = []
    for block in data.decode("ascii").split("ENDMDL"):
        if not block.strip():
            continue
        lines = block.splitlines()
        atoms = {
            int(s[6:11]): tuple(map(float, (s[30:38], s[38:46], s[46:54])))
            for s in lines
            if s.startswith(("ATOM  ", "HETATM"))
        }
        coords = np.array([atoms[int(s)] for s in serials])
        diff = coords - refs
        # Keep all reference-derived graph bijections. Contract per-atom squared
        # displacement in the fixed receptor frame, independently of pose_probe.
        distances = np.einsum("gij,gij->g", diff, diff)
        rms = math.sqrt(float(min(distances)) / len(serials))
        scores = [
            float(s.split()[3]) for s in lines if s.startswith("REMARK VINA RESULT:")
        ]
        if len(scores) != 1 or not math.isfinite(rms):
            raise ValueError("Malformed native PDBQT")
        result.append((rms, scores[0], float(tree.query(coords)[0].min())))
    return result


def identity(r):
    return (r["regime"], r["engine"], r["task_id"], int(r["seed"]))


def groups(inputs, by):
    out = defaultdict(list)
    for r in inputs:
        out[tuple(r[k] for k in by)].append(r)
    return out


def audit_raw(a, tasks, cells):
    source = [json.loads(l) for l in (a.raw / "runs.jsonl").read_text().splitlines()]
    ranks = groups(
        rows(resolve(a.tables / "ranks.csv")), ("regime", "engine", "task_id", "seed")
    )
    expected = {
        (k[0], k[1], k[2], int(k[3])): sorted(rr, key=lambda x: int(x["rank"]))
        for k, rr in ranks.items()
    }
    progress = Counter()
    errors = []
    hashes = {}
    stages = defaultdict(list)
    fates = defaultdict(Counter)
    receipts = {identity(r): r for r in source}
    bench_dir = a.tasks.parent.parent
    registry = {r["engine"]: r for r in rows(bench_dir / "engine_lock.csv")}
    freeze = json.loads((a.tasks.parent / "lock.json").read_bytes())
    if hashlib.sha256(a.tasks.read_bytes()).hexdigest() != freeze["manifest_sha256"]:
        raise ValueError("Task manifest differs from frozen bytes")
    if len(receipts) != len(source) or receipts.keys() != cells.keys():
        raise ValueError("Attempt keys differ")
    schedule = {}
    for plan in sorted(a.raw.glob("plan-*.json")):
        data = plan.read_bytes()
        if plan.stem != "plan-" + hash_blob(data)[:16]:
            raise ValueError(f"Schedule hash changed: {plan.name}")
        for task_id, engine, seed, regime, flags in json.loads(data):
            key = (regime, engine, task_id, seed)
            if key in schedule and schedule[key] != flags:
                raise ValueError(f"Conflicting registered flags for {key}")
            schedule[key] = flags
    if schedule and not receipts.keys() <= schedule.keys():
        raise ValueError("Observed receipt absent from frozen schedule")
    if schedule:
        progress["scheduled_distinct"] = len(schedule)
        progress["scheduled_pending"] = len(schedule.keys() - receipts.keys())
    for key, r in receipts.items():
        c = cells[key]
        task = tasks[r["task_id"]]
        spec = registry[r["engine"]]
        if (
            r["source_commit"] != spec["commit"]
            or r["elf_sha256"] != spec["elf_sha256"]
        ):
            raise ValueError(f"Source or binary identity mismatch: {key}")
        for field in ("reference", "receptor", "ligand"):
            if r[field + "_sha256"] != freeze["inputs"][task[field]]:
                raise ValueError(f"Input identity mismatch: {key} {field}")
        opts = r["options"]

        def setting(flag, options=opts):
            return options[options.index("--" + flag) + 1]

        if key in schedule:
            flags = schedule[key]
            if len(flags) % 2 or any(
                setting(f.removeprefix("--")) != v
                for f, v in zip(flags[::2], flags[1::2])
            ):
                raise ValueError(f"Receipt options differ from schedule: {key}")
        if int(setting("seed")) != key[-1] or int(setting("cpu")) != 1:
            raise ValueError(f"Runtime seed/thread mismatch: {key}")
        for axis in "xyz":
            for name in ("center", "size"):
                if float(setting(f"{name}_{axis}")) != float(task[f"{name}_{axis}"]):
                    raise ValueError(f"Box mismatch: {key}")
        if r["regime"] == "nominal" and any(
            int(setting(k)) != v
            for k, v in (
                ("max_evals", 12000),
                ("exhaustiveness", 3),
                ("num_modes", 9),
                ("energy_range", 100),
            )
        ):
            raise ValueError(f"Nominal budget mismatch: {key}")
        if r["regime"] == "native" and any(
            k in opts
            for k in (
                "--max_evals",
                "--exhaustiveness",
                "--num_modes",
                "--energy_range",
            )
        ):
            raise ValueError(f"Native defaults overridden: {key}")
        if ("--smooth_cutoff" in opts) != ("--smooth_cutoff" in spec["flags"].split()):
            raise ValueError(f"Cutoff profile mismatch: {key}")
        if r["status"] != c["status"]:
            raise ValueError(f"Execution status differs: {key}")
        for metric in ("cpu_s", "wall_s", "peak_rss_kib"):
            equal(float(r[metric]), c[metric], (key, metric))
        log = (a.raw / r["log"]).read_bytes()
        if hash_blob(log) != r["log_sha256"]:
            raise ValueError(f"Changed log: {key}")
        observed = []
        for stage in STAGES:
            # Counters are independent native output fields. Count every printed
            # occurrence, regardless of the recorder's trajectory prefix handling.
            v = [
                int(s) for s in re.findall(rb"\b" + stage.encode() + rb"=(\d+)\b", log)
            ]
            total = sum(v) if v else None
            if total != r[stage]:
                raise ValueError(f"Native stage count differs: {key} {stage}")
            observed.append(total)
        stages[(r["regime"], r["engine"])].append(observed)
        progress["attempts"] += 1
        fates[(r["regime"], r["engine"])][c["outcome"]] += 1
        if r["status"] != "ok":
            if key in expected:
                raise ValueError("Scored a failed/empty execution")
            continue
        blob = (a.raw / r["pose"]).read_bytes()
        h = hash_blob(blob)
        if h != r["pose_sha256"]:
            raise ValueError("Changed coordinates")
        hashes[key] = h
        serials, ref = map_reference(a.data / task["reference"], r["reference_sha256"])
        tree = contact_tree(a.data / task["receptor"], r["receptor_sha256"])
        values = rms_modes(blob, serials, ref, tree)
        if len(values) != len(expected[key]) or len(values) != r["published_n"]:
            raise ValueError(f"Mode count differs: {key}")
        for i, ((distance, score, nearest), rank) in enumerate(
            zip(values, expected[key])
        ):
            errors.append(abs(distance - float(rank["rmsd_A"])))
            equal(distance, float(rank["rmsd_A"]), (key, i, "rmsd"))
            equal(score, float(rank["score"]), (key, i, "energy"))
            equal(
                nearest,
                float(rank["nearest_receptor_heavy_A"]),
                (key, i, "nearest contact"),
            )
        ds = [x[0] for x in values]
        top = ds[0]
        best = min(ds)
        truth = {
            "hard_clash_top1": int(values[0][2] < 1),
            "top1_A": top,
            "best3_A": min(ds[:3]),
            "best5_A": min(ds[:5]),
            "oracle_A": best,
            "regret_A": top - best,
            "top1_hit": int(top <= 2),
            "pool_hit": int(best <= 2),
            "severe_top1": int(top > 5),
        }
        for m, v in truth.items():
            equal(v, c[m], (key, m))
        state = "top1_hit" if top <= 2 else "ranking_miss" if best <= 2 else "pool_miss"
        if c["outcome"] != state:
            raise ValueError(f"Fate differs: {key}")
        progress["ok"] += 1
        progress["ranks"] += len(ds)
    output = []
    for (regime, e), rr in sorted(stages.items()):
        counts = {
            "regime": regime,
            "engine": e,
            "attempts": len(rr),
            "valid": sum(
                r["status"] == "ok" for k, r in receipts.items() if k[:2] == (regime, e)
            ),
        }
        for i, k in enumerate(STAGES):
            valid = [r[i] for r in rr if r[i] is not None]
            counts[k + "_measured"] = len(valid)
            counts[k + "_sum"] = sum(valid) if valid else None
        output.append(counts)
    write(a.out / "native_counter_coverage.csv", output)
    pairs = []
    components = []
    examples = []
    for regime in sorted({k[0] for k in receipts}):
        engines = {k[1] for k in receipts if k[0] == regime}
        for e, b in sorted(
            set(CONTROLS) | {(e, b) for e in engines for b in BASELINES if e != b}
        ):
            ks = {k[2:] for k in receipts if k[:2] == (regime, e)} & {
                k[2:] for k in receipts if k[:2] == (regime, b)
            }
            if not ks:
                continue
            valid = [
                k for k in ks if (regime, e, *k) in hashes and (regime, b, *k) in hashes
            ]
            transitions = Counter(
                (cells[(regime, b, *k)]["outcome"], cells[(regime, e, *k)]["outcome"])
                for k in ks
            )
            groups_count = {
                f"{s}_to_{t}": n for (s, t), n in sorted(transitions.items())
            }
            nn = sum(hashes[(regime, e, *k)] == hashes[(regime, b, *k)] for k in valid)
            pairs.append(
                dict(
                    regime=regime,
                    engine=e,
                    baseline=b,
                    paired_attempts=len(ks),
                    valid_pairs=len(valid),
                    byte_identical_pools=nn,
                    different_pools=len(valid) - nn,
                    **groups_count,
                )
            )
            primary = [k for k in valid if k[1] == 410017]
            if e == "stable" and b == "official":
                outcomes = defaultdict(list)
                for task_id, seed in primary:
                    x = cells[(regime, e, task_id, seed)]
                    y = cells[(regime, b, task_id, seed)]
                    if x["outcome"] != y["outcome"] and "top1_hit" in (
                        x["outcome"],
                        y["outcome"],
                    ):
                        outcomes[(y["outcome"], x["outcome"])].append(
                            (abs(x["top1_A"] - y["top1_A"]), task_id)
                        )
                for (before, after), members in sorted(outcomes.items()):
                    absolute, task_id = sorted(members)[len(members) // 2]
                    sample = {
                        "regime": regime,
                        "seed": 410017,
                        "baseline": b,
                        "engine": e,
                        "baseline_outcome": before,
                        "engine_outcome": after,
                        "n_in_transition": len(members),
                        "selection": "upper median absolute Top-1 change; lexicographic task ID breaks ties",
                        "task_id": task_id,
                        "abs_top1_delta": absolute,
                    }
                    for label, role in (("baseline", b), ("engine", e)):
                        rr = expected[(regime, role, task_id, 410017)]
                        best = min(
                            rr, key=lambda r: (float(r["rmsd_A"]), int(r["rank"]))
                        )
                        for name, val in (
                            ("top1_rmsd_A", rr[0]["rmsd_A"]),
                            ("top1_score", rr[0]["score"]),
                            ("oracle_rmsd_A", best["rmsd_A"]),
                            ("oracle_rank", best["rank"]),
                            ("oracle_score", best["score"]),
                        ):
                            sample[label + "_" + name] = val
                    examples.append(sample)
            groups_ = defaultdict(list)
            for t, seed in primary:
                x = cells[(regime, e, t, seed)]
                y = cells[(regime, b, t, seed)]
                xr = expected[(regime, e, t, seed)]
                yr = expected[(regime, b, t, seed)]
                common_k = min(len(xr), len(yr))
                best_x = min(float(v["rmsd_A"]) for v in xr[:common_k])
                best_y = min(float(v["rmsd_A"]) for v in yr[:common_k])
                record = {
                    "target": x["target"],
                    "top1": x["top1_A"] - y["top1_A"],
                    "all_published_oracle": x["oracle_A"] - y["oracle_A"],
                    "all_published_regret": x["regret_A"] - y["regret_A"],
                    "matched_k_oracle": best_x - best_y,
                    "matched_k_regret": (x["top1_A"] - best_x) - (y["top1_A"] - best_y),
                    "matched_k_near_native": int(best_x <= 2) - int(best_y <= 2),
                    "baseline_modes": len(yr),
                    "engine_modes": len(xr),
                    "common_k": common_k,
                }
                for field in ("all", "split", "task_type", "family"):
                    groups_[(field, "all" if field == "all" else x[field])].append(
                        record
                    )
            for (field, label), rr in sorted(groups_.items()):
                base = {
                    "regime": regime,
                    "seed": 410017,
                    "engine": e,
                    "baseline": b,
                    "field": field,
                    "group": label,
                    "valid_pairs": len(rr),
                    "unequal_pool_sizes": sum(
                        r["baseline_modes"] != r["engine_modes"] for r in rr
                    ),
                }
                by = groups(rr, ("target",))
                base["target_blocks"] = len(by)
                for metric in rr[0]:
                    if metric == "target":
                        continue
                    vals = np.array(
                        [mean(r[metric] for r in by[k]) for k in sorted(by)]
                    )
                    base[metric] = mean(vals)
                    if len(vals) > 1 and metric in (
                        "top1",
                        "all_published_oracle",
                        "all_published_regret",
                        "matched_k_oracle",
                        "matched_k_regret",
                    ):
                        lo, hi = np.percentile(
                            (block_counts(len(vals)) @ vals) / len(vals), [2.5, 97.5]
                        )
                        base[metric + "_lo95"] = lo
                        base[metric + "_hi95"] = hi
                for prefix in ("all_published", "matched_k"):
                    equal(
                        base["top1"],
                        base[prefix + "_oracle"] + base[prefix + "_regret"],
                        (regime, e, b, field, label),
                    )
                components.append(base)
    write(a.out / "published_pool_components.csv", components)
    write(a.out / "paired_pool_parity.csv", pairs)
    write(a.out / "transition_examples.csv", examples)
    return dict(**progress, max_abs_coordinate_replay_error_A=max(errors, default=0.0))


@lru_cache(512)
def block_counts(n):
    indices = np.random.default_rng(20261129).integers(n, size=(2000, n))
    return np.array([np.bincount(v, minlength=n) for v in indices])


def read_properties(r, task, prop, density):
    lig = prop[(r["target"], task["ligand_pdb"])]
    rec = (
        None
        if r["task_type"] == "apo_holo"
        else prop[(r["target"], task["receiver_pdb"])]
    )
    flex = int(lig["rotors"])
    n = int(lig["heavy_atoms"])
    q = int(lig["charge"])
    return {
        "source_density": (
            "not reported"
            if not math.isfinite(
                density.get((r["target"], task["ligand_pdb"]), math.nan)
            )
            else "<0.80"
            if density[(r["target"], task["ligand_pdb"])] < 0.8
            else ">=0.80"
        ),
        "all": "all",
        "split": r["split"],
        "task_type": r["task_type"],
        "family": r["family"],
        "ligand_flex": "0-4" if flex < 5 else "5-9" if flex < 10 else "10+",
        "ligand_size": "<25" if n < 25 else "25-34" if n < 35 else "35+",
        "ligand_charge": "negative" if q < 0 else "positive" if q > 0 else "neutral",
        "receiver_metal": "unassigned apo"
        if rec is None
        else "present"
        if rec["metals"]
        else "absent",
        "receiver_water": "unassigned apo"
        if rec is None
        else "near native ligand"
        if int(rec["waters_within_3p5"])
        else "none within 3.5 A",
        "receiver_hydrophobic": "unassigned apo"
        if rec is None
        else ">=0.5"
        if float(rec["hydrophobic_contact_fraction"]) >= 0.5
        else "<0.5",
        "receiver_openness": "unassigned apo"
        if rec is None
        else "one or more open rays"
        if float(rec["open_rays_fraction"]) > 0
        else "no open ray",
    }


def audit_overview(a, tasks, cells):
    # Use native receptor descriptors and the primary-seed task/engine rows as
    # independent inputs. Recompute every grouping, weighting and paired delta.
    prop = {(r["target"], r["pdb"]): r for r in rows(a.complexes)}
    density_file = a.complexes.parent.parent / "deposit_validation.csv"
    density = (
        {(r["target"], r["pdb"]): number(r["rscc"]) for r in rows(density_file)}
        if density_file.exists()
        else {}
    )
    blocks = defaultdict(dict)
    for (regime, e, task, seed), r in cells.items():
        if seed != 410017:
            continue
        for field, value in read_properties(r, tasks[task], prop, density).items():
            blocks[(regime, field, value, e)][task] = r
    summary = rows(a.overview / "overview.csv.gz")
    for r in summary:
        key = tuple(r[c] for c in ("regime", "field", "group", "engine"))
        rr = list(blocks[key].values())
        t = groups(rr, ("family", "target"))
        if len(rr) != int(r["cells"]) or len(t) != int(r["targets"]):
            raise ValueError(f"Wrong denominator: {key}")
        for m in MEASURES:
            if r["weighting"] == "sample":
                vals = [x[m] for x in rr]
            elif r["weighting"] == "target":
                vals = [mean(x[m] for x in v) for v in t.values()]
            else:
                families = defaultdict(list)
                for (family, _), v in t.items():
                    families[family].append(mean(x[m] for x in v))
                vals = [mean(z) for z in families.values()]
            equal(mean(vals), number(r[m]), (key, m))
    contrasts = rows(a.overview / "contrasts.csv.gz")
    for row in contrasts:
        pre = tuple(row[c] for c in ("regime", "field", "group"))
        x = blocks[(*pre, row["engine"])]
        y = blocks[(*pre, row["baseline"])]
        m = row["metric"]
        by = defaultdict(list)
        for k in sorted(x.keys() & y.keys()):
            v = x[k][m] - y[k][m]
            if math.isfinite(v):
                by[x[k]["target"]].append(v)
        vals = np.array([mean(by[t]) for t in sorted(by)])
        if len(vals) != int(row["targets"]) or sum(map(len, by.values())) != int(
            row["cells"]
        ):
            raise ValueError(f"Wrong paired denominator: {row}")
        equal(mean(vals), float(row["mean_delta"]), (pre, m, "target effect"))
        if len(vals) > 1:
            b = (block_counts(len(vals)) @ vals) / len(vals)
            lo, hi = np.percentile(b, [2.5, 97.5])
            equal(lo, number(row["lo95"]), (pre, m, "lo95"))
            equal(hi, number(row["hi95"]), (pre, m, "hi95"))
        elif row["lo95"] or row["hi95"]:
            raise ValueError("Unsupported interval")
    frontier = rows(a.overview / "frontier.csv.gz")
    for (regime,), rr in groups(frontier, ("regime",)).items():
        measures = {}
        for row in rr:
            e = row["engine"]
            per_target = groups(
                list(blocks[(regime, "all", "all", e)].values()), ("target",)
            )
            measures[e] = [
                mean(mean(c[f] for c in v) for v in per_target.values())
                for f in ("cpu_s", "top1_A")
            ]
        for row in rr:
            e = row["engine"]
            x, y = measures[e]
            equal(x, float(row["target_equal_cpu_s"]), (regime, e, "cpu"))
            equal(y, float(row["target_equal_top1_A"]), (regime, e, "top1"))
            d = {
                name
                for name, (p, q) in measures.items()
                if p <= x and q <= y and (p < x or q < y)
            }
            if d != set(filter(None, row["dominated_by"].split("|"))) or bool(
                d
            ) == bool(int(row["nondominated"])):
                raise ValueError(f"Pareto membership differs: {regime} {e} {d}")
    return {
        "overview_rows": len(summary),
        "paired_comparisons": len(contrasts),
        "frontier_rows": len(frontier),
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("tasks", "complexes", "data", "raw", "tables", "overview", "out"):
        p.add_argument(name, type=Path)
    a = p.parse_args()
    a.out.mkdir(exist_ok=True, parents=True)
    tasks = {r["task_id"]: r for r in rows(a.tasks)}
    cs = rows(resolve(a.tables / "cells.csv"))
    cells = {}
    for r in cs:
        k = identity(r)
        if k in cells:
            raise ValueError(f"Duplicate attempt {k}")
        for m in MEASURES:
            r[m] = number(r[m])
        cells[k] = r
    audit = audit_raw(a, tasks, cells)
    audit.update(audit_overview(a, tasks, cells))
    (a.out / "replay.json").write_text(
        json.dumps(audit, indent=2, sort_keys=True) + "\n"
    )
    print(json.dumps(audit, sort_keys=True))


if __name__ == "__main__":
    main()
