"""Recalculate affinity metrics from full poses, process receipts and source tables."""
import argparse
import csv
import gzip
import hashlib
import io
import itertools
import json
import math
import statistics
import tarfile
from collections import defaultdict
from pathlib import Path

import numpy as np

from observe import FIELDS, certify, identities

HERE = Path(__file__).resolve().parent
GROUP = ("cohort", "budget", "target", "assay", "endpoint", "pH", "receptor", "arm")
REGIMES = {"affinity": "nominal", "native": "native"}
KEYS = ("rho", "tau_b", "pair_accuracy", "threefold_accuracy", "sd_filtered_accuracy",
        "offset_abs_mae", "offset_abs_rmse", "offset_pair_mae", "offset_pair_rmse",
        "flat_abs_mae", "flat_abs_rmse", "linear_abs_mae", "linear_abs_rmse",
        "linear_pair_mae", "linear_pair_rmse")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def write(path, records):
    out = io.StringIO()
    fields = list(dict.fromkeys(k for row in records for k in row))
    table = csv.DictWriter(out, fields, lineterminator="\n")
    table.writeheader()
    for record in records:
        table.writerow({k: ("" if not np.isfinite(v) else f"{v:.10g}") if isinstance(v, (float, np.floating))
                        else v for k, v in record.items()})
    payload = out.getvalue().encode()
    path.write_bytes(gzip.compress(payload, mtime=0) if path.suffix == ".gz" else payload)


def read_labels(repo):
    mapping = defaultdict(list)
    for row in rows(repo / "benchmarks/geometry_comparison/affinity/panel.csv"):
        if row["target"] == "BACE1":
            mapping[(row["assay"], row["compound"])].append(
                ("Ki", "", float(row["value_nM"]), None, row["scaffold"]))
    scaffolds = {r["compound"]: r["scaffold"] for r in rows(
        repo / "benchmarks/research_rebuild/native/results/folate_scaffolds.csv")}
    for row in rows(repo / "benchmarks/diverse100/holdout_round/assay/folr1_itc.csv"):
        compound = row["ligand"].replace(" ", "_")
        if row["protocol_group"] == "direct":
            mapping[("Wibowo_direct_ITC", compound)].append(("Kd", row["pH"],
                float(row["Kd_nM"]), float(row["SD_nM"]), scaffolds[compound]))
    return mapping


def verify_job(receipt, path, inputs, plan):
    for filename, identity in receipt["inputs"].items():
        if sha(inputs / filename) != identity:
            raise ValueError("Changed input " + filename)
    if receipt["binary_sha256"] != plan["arms"][receipt["arm"]]["elf"]:
        raise ValueError("ELF changed")
    if receipt["log_sha256"] != sha(path.with_suffix(".log")):
        raise ValueError("Changed log " + path.name)
    pose = path.with_suffix(".pdbqt")
    if receipt["pose_sha256"] != (sha(pose) if pose.exists() else None):
        raise ValueError("Changed pose " + path.name)
    if receipt["status"] == "ok" and receipt["exit_code"] != 0:
        raise ValueError("Successful receipt with nonzero exit")
    if any(not math.isfinite(receipt[k]) or receipt[k] < 0 for k in ("cpu_s", "wall_s", "peak_rss_kib")):
        raise ValueError("Invalid process resource accounting")
    if receipt["status"] != "ok":
        return None
    if receipt["arm"] in ("halton", "stable"):
        import re
        log = path.with_suffix(".log").read_text()
        trajectory_count = 8 if receipt["regime"] == "native" else 2
        for k in FIELDS:
            vals = [int(v) for v in re.findall(r"\b" + k + r"=(\d+)", log)]
            if len(vals) != (1 if k == "explicit_evals" else trajectory_count) or sum(vals) != receipt["counters"][k]:
                raise ValueError("Invalid stage counts " + path.name)
    result = [float(line.split()[3]) for line in pose.read_text().splitlines()
              if line.startswith("REMARK VINA RESULT:")]
    if not result:
        raise ValueError("Successful receipt has no scores")
    return result[0]


def collect(repo, old, fresh, plan):
    labels = read_labels(repo)
    observer_lock = identities(repo)
    certificates = []
    all_runs, seed_rows = [], []
    unique = set()
    shared_inputs = {}
    expected = set()
    for (assay, mol), obs in labels.items():
        receptors = ["4LRH"] if assay == "Wibowo_direct_ITC" else ["4DJW", "4GID"]
        for rec, arm, seed in itertools.product(receptors, plan["arms"], (89513, 89527)):
            expected.add(("archive", "nominal", rec, mol, arm, seed))
    for arm, mol, seed, regime in itertools.product(plan["arms"], plan["compounds"], plan["seeds"], REGIMES.values()):
        expected.add(("fresh", regime, "4LRH", mol, arm, seed))
    for cohort, root in (("archive", old), ("fresh", fresh)):
        files = (root / "raw").glob("affinity.*.json" if cohort == "archive" else "*.json")
        poses = {}
        for path in sorted(files):
            job = json.loads(path.read_text())
            arm = job["arm"]
            if arm not in plan["arms"]:
                continue
            score = verify_job(job, path, root / "inputs", plan)
            t = job["task"]
            rec = t["task_id"][:4]
            regime = REGIMES[job["regime"]]
            kind = (cohort, regime, rec, t["compound"], arm, job["seed"])
            shared_key = (rec, t["compound"])
            shared = shared_inputs.setdefault(shared_key, job["inputs"])
            if shared != job["inputs"]:
                raise ValueError("Unpaired receptor, ligand or box inputs")
            args = job["argv"]
            fixed_flags = list(plan["arms"][arm]["flags"])
            if arm in ("stable", "halton"):
                fixed_flags += ["--search_counters"]
            if rec == "4LRH":
                box = [str(value) for k in ("center", "size")
                       for axis, v in zip("xyz", plan[k]) for value in ("--" + k + "_" + axis, v)]
            else:
                box = ["--config", "prepared/" + rec + ".box"]
            budget_flags = plan["nominal"] if regime == "nominal" else []
            required = ["--receptor", t["receptor"], "--ligand", t["ligand"], *box,
                        "--seed", str(job["seed"]), "--cpu", "1", *budget_flags, *fixed_flags]
            if args != [*required, "--out", "../raw/" + path.with_suffix(".pdbqt").name]:
                raise ValueError("Unexpected command " + path.name)
            if kind in unique or kind not in expected:
                raise ValueError(kind)
            unique.add(kind)
            seed = dict(cohort=cohort, budget=regime, target=t["target"], assay=t["assay"], receptor=rec,
                        compound=t["compound"], arm=arm, seed=job["seed"], score=score,
                        status=job["status"], exit_code=job["exit_code"], cpu_s=job["cpu_s"], wall_s=job["wall_s"],
                        rss_kib=job["peak_rss_kib"], **job["counters"], pose_sha256=job["pose_sha256"])
            seed["telemetry_provenance"] = "stock" if arm in ("halton", "stable") else "unavailable"
            seed["nominal_full_pose_replay"] = ""
            if cohort == "fresh":
                if arm in observer_lock:
                    cert = certify(path, root / "observers/raw" / path.name, observer_lock)
                    certificates.append(cert)
                    if cert["certificate"] == "certified":
                        seed.update({k: cert[k] for k in FIELDS})
                        seed["telemetry_provenance"] = "pose_matched_passive_observer"
                if regime == "nominal":
                    seed["nominal_full_pose_replay"] = (
                        job["status"] == "ok" and historical_poses.get(kind[1:]) == job["pose_sha256"])
            all_runs.append(seed)
            poses[kind[1:]] = job["pose_sha256"]
            for endpoint, ph, value, sd, scaffold in labels[t["assay"], t["compound"]]:
                seed_rows.append(dict(**seed, endpoint=endpoint, pH=ph, nM=value, sd_nM=sd, scaffold=scaffold))
        if cohort == "archive":
            historical_poses = poses
    if unique != expected:
        raise ValueError(("Missing jobs", sorted(expected - unique)))
    return all_runs, seed_rows, certificates


def weighted_mean(value, weight):
    value = np.broadcast_to(value, weight.shape)
    valid = (weight > 0) & np.isfinite(value)
    return np.divide(np.where(valid, value * weight, 0).sum(axis=1),
                     np.where(valid, weight, 0).sum(axis=1))


def weighted_rank_corr(x, y, w):
    def ranks(v):
        less = np.less.outer(v, v)
        equal = np.equal.outer(v, v)
        return w @ (less + equal * 0.5)
    a, b = ranks(x), ranks(y)
    a -= weighted_mean(a, w)[:, None]
    b -= weighted_mean(b, w)[:, None]
    return (w * a * b).sum(axis=1) / np.sqrt((w * a**2).sum(axis=1) * (w * b**2).sum(axis=1))


def folds(x, y, w, excluded):
    """Each column omits one or two whole ligand IDs, with multiplicity."""
    n = len(x)
    keep = np.ones((n, len(excluded)), dtype=float)
    for col, ids in enumerate(excluded):
        keep[list(ids), col] = 0
    counts = w @ keep
    sx, sy = (w * x) @ keep, (w * y) @ keep
    xx, xy = (w * x**2) @ keep, (w * x * y) @ keep
    denominator = counts * xx - sx**2
    slope = np.divide(counts * xy - sx * sy, denominator,
                      out=np.full_like(denominator, np.nan), where=denominator > 1e-9)
    return sy / counts, (sy - sx) / counts, slope, (sy - slope * sx) / counts


def evaluate(x, y, sd_filter, w):
    n = len(x)
    ai, bi = np.triu_indices(n, 1)
    dx, dy = x[bi] - x[ai], y[bi] - y[ai]
    sx, sy = np.sign(dx), np.sign(dy)
    wp = w[:, ai] * w[:, bi]
    eligible = abs(dy) >= math.log10(3) - 1e-13
    points = (np.sign(dx * dy) + 1) / 2
    flat, offset, slope, intercept = folds(x, y, w, [(i,) for i in range(n)])
    _, pair_offset, pair_slope, _ = folds(x, y, w, list(zip(ai, bi)))
    absolute = dict(offset_abs=x + offset, flat_abs=flat, linear_abs=intercept + slope * x)
    predicted_delta = np.where(np.isfinite(pair_offset), dx, np.nan)
    delta = dict(offset_pair=predicted_delta, linear_pair=pair_slope * dx)
    metrics = dict(rho=weighted_rank_corr(x, y, w),
        tau_b=(wp * sx * sy).sum(axis=1) / np.sqrt((wp * sx**2).sum(axis=1) * (wp * sy**2).sum(axis=1)),
        pair_accuracy=weighted_mean(points, wp * (sy != 0)),
        threefold_accuracy=weighted_mean(points, wp * eligible),
        sd_filtered_accuracy=weighted_mean(points, wp * sd_filter))
    for key, predictions in {**absolute, **delta}.items():
        err, weights = (predictions - y, w) if key in absolute else (predictions - dy, wp)
        metrics[key + "_mae"] = weighted_mean(abs(err), weights)
        metrics[key + "_rmse"] = np.sqrt(weighted_mean(err**2, weights))
    return metrics, absolute, delta


def summarize(seed_rows, levels=GROUP):
    groups = defaultdict(lambda: defaultdict(list))
    for row in seed_rows:
        groups[tuple(row[k] for k in levels)][row["compound"]].append(row)
    compounds, pairs, metrics, contrasts = [], [], [], []
    arm_bootstraps = defaultdict(dict)
    for key, by_compound in sorted(groups.items()):
        meta = dict(zip(levels, key))
        names = sorted(by_compound)
        ligands = []
        for name in names:
            rs = by_compound[name]
            v = rs[0]
            scores = [r["score"] for r in rs if r["score"] is not None]
            n = len(scores)
            row = dict(meta, compound=name, scaffold=v["scaffold"], nM=v["nM"], sd_nM=v["sd_nM"],
                observed_pK=9 - math.log10(v["nM"]), expected_seeds=len(rs), completed_seeds=n,
                median_score=statistics.median(scores) if n else None,
                seed_min_score=min(scores) if n else None, seed_max_score=max(scores) if n else None)
            compounds.append(row)
            if n == len(rs):
                ligands.append(row)
        if len(ligands) < 2:
            metrics.append(dict(**meta, ligands=len(ligands), total_ligands=len(names), all_pairs=0))
            continue
        n = len(ligands)
        x = -np.array([r["median_score"] for r in ligands])
        y = np.array([r["observed_pK"] for r in ligands])
        current = []
        for a, b in itertools.combinations(range(n), 2):
            one, two = ligands[a], ligands[b]
            ka, kb = one["nM"], two["nM"]
            dx, dy = x[b] - x[a], y[b] - y[a]
            eligible = max(ka, kb) / min(ka, kb) >= 3
            propagated = screening = None
            if one["sd_nM"] is not None and two["sd_nM"] is not None:
                sa, sb = one["sd_nM"], two["sd_nM"]
                propagated = math.hypot(sa / ka, sb / kb) / math.log(10)
                screening = bool(eligible and abs(ka - kb) > sa + sb)
            current.append(dict(**meta, ligand_a=one["compound"], ligand_b=two["compound"],
                measured_pK_b_minus_a=dy, independent_first_order_sd=propagated,
                score_a_minus_b=dx, score_direction_tie=dx == 0, experimental_tie=dy == 0,
                direction_credit=(np.sign(dx * dy) + 1) / 2 if dy else None,
                threefold=eligible, sd_sensitivity=screening))
        draws = np.random.default_rng(94017).multinomial(n, [1 / n] * n, size=4096)
        w = np.vstack((np.ones(n), draws))
        with np.errstate(divide="ignore", invalid="ignore"):
            estimate, absolute, delta = evaluate(x, y, np.array([r["sd_sensitivity"] is True for r in current]), w)
        if levels == GROUP:
            group = tuple((k, v) for k, v in meta.items() if k != "arm")
            arm_bootstraps[group][meta["arm"]] = ([r["compound"] for r in ligands], estimate)
        for i, row in enumerate(ligands):
            for name, pred in absolute.items():
                row[name + "_oof_pK"] = pred[0, i]
            # Conditional on one copy of the withheld ID, the n-1 training
            # draws are exactly a multinomial resample of the other n-1 IDs.
            boot = absolute["linear_abs"][1:, i]
            boot = boot[(w[1:, i] == 1) & np.isfinite(boot)]
            lo, hi = np.quantile(boot, [0.025, 0.975]) if len(boot) else (None, None)
            row.update(linear_training_boot_pK_lo=lo, linear_training_boot_pK_hi=hi,
                       linear_training_boot_defined=len(boot))
        for i, (row, (a, b)) in enumerate(zip(current, itertools.combinations(range(n), 2))):
            for name, pred in delta.items():
                row[name + "_oof_pK_b_minus_a"] = pred[0, i]
            boot = delta["linear_pair"][1:, i]
            boot = boot[(w[1:, a] == 1) & (w[1:, b] == 1) & np.isfinite(boot)]
            lo, hi = np.quantile(boot, [0.025, 0.975]) if len(boot) else (None, None)
            row.update(linear_training_boot_delta_lo=lo, linear_training_boot_delta_hi=hi,
                       linear_training_boot_defined=len(boot))
        pairs.extend(current)
        summary = dict(**meta, ligands=n, total_ligands=len(names), all_pairs=len(current),
                       unequal_pairs=sum(not r["experimental_tie"] for r in current),
                       threefold_pairs=sum(r["threefold"] for r in current),
                       threefold_correct=sum(r["direction_credit"] for r in current if r["threefold"]),
                       sd_filtered_pairs=sum(r["sd_sensitivity"] is True for r in current))
        for name in KEYS:
            values = estimate[name]
            boot = values[1:][np.isfinite(values[1:])]
            lo, hi = np.quantile(boot, [0.025, 0.975]) if boot.size else (None, None)
            summary.update({name: values[0], name + "_lo": lo, name + "_hi": hi, name + "_draws": len(boot)})
        metrics.append(summary)
    for group, arms in arm_bootstraps.items():
        if "halton" not in arms:
            continue
        ids, h = arms["halton"]
        for other in ("official", "parent", "stable"):
            if other not in arms or arms[other][0] != ids:
                continue
            for k in KEYS:
                difference = h[k] - arms[other][1][k]
                boot = difference[1:][np.isfinite(difference[1:])]
                lo, hi = np.quantile(boot, [0.025, 0.975]) if boot.size else (None, None)
                contrasts.append(dict(group, candidate="halton", reference=other, metric=k,
                    difference=difference[0], paired_ligand_lo=lo, paired_ligand_hi=hi,
                    defined_draws=len(boot), total_draws=4096))
    return compounds, pairs, metrics, contrasts


def failed_observers(fresh, observer_lock):
    output = []
    with tarfile.open(HERE / "failed_observers.tar.xz") as archive:
        names = [m.name for m in archive if m.name.endswith(".json")]
        for name in sorted(names):
            r = json.load(archive.extractfile(name))
            stock = json.loads((fresh / "raw" / Path(name).name).read_text())
            log = archive.extractfile(name[:-5] + ".log").read()
            if (hashlib.sha256(log).hexdigest() != r["log_sha256"] or
                    r["status"] != "empty" or r["pose_sha256"] is not None or
                    r["binary_sha256"] != observer_lock[r["arm"]] or r["argv"] != stock["argv"] or
                    r["inputs"] != stock["inputs"]):
                raise ValueError("Incorrect first observer failure receipt")
            output.append(dict(arm=r["arm"], budget=REGIMES[r["regime"]], compound=r["task"]["compound"],
                seed=r["seed"], exit=r["exit_code"], status=r["status"], pose_recorded=False,
                observer_cpu_s=r["cpu_s"], observer_wall_s=r["wall_s"], observer_rss_kib=r["peak_rss_kib"],
                failure="relative_out_from_symbolic_input_directory",
                pose_authenticated_counts_used=False))
    if len(output) != 16:
        raise ValueError("Wrong failed observer denominator")
    return output


def cost_summary(runs):
    grouped = defaultdict(list)
    keys = ("cohort", "budget", "target", "assay", "receptor", "arm")
    for row in runs:
        grouped[tuple(row[k] for k in keys)].append(row)
    result = []
    for group, records in sorted(grouped.items()):
        valid = [r for r in records if all(r[k] is not None for k in FIELDS)]
        row = dict(zip(keys, group))
        row.update(attempted=len(records), success=sum(r["status"] == "ok" for r in records),
            empty=sum(r["status"] == "empty" for r in records), timeout=sum(r["status"] == "timeout" for r in records),
            other_failed=sum(r["status"] not in ("ok", "empty", "timeout") for r in records),
            stock_cpu_s_sum=sum(r["cpu_s"] for r in records), stock_process_wall_s_sum=sum(r["wall_s"] for r in records),
            stock_wall_s_median=statistics.median(r["wall_s"] for r in records),
            stock_max_peak_rss_kib=max(r["rss_kib"] for r in records), measured_telemetry_jobs=len(valid))
        row.update({k + "_sum_over_measured": sum(r[k] for r in valid) if valid else None for k in FIELDS})
        result.append(row)
    return result


def link_measurements(compounds, master):
    normalized = {r["measurement_id"]: r for r in rows(master)}
    links = {}
    for r in compounds:
        assay, ligand = r["assay"], r["compound"]
        if assay == "Wibowo_direct_ITC":
            assay = "WIBOWO-FOLR1-" + r["pH"] + "-direct"
        identity = assay + "/" + ligand
        if identity in links:
            continue
        m = normalized.get(identity)
        if m is None and assay != "CHEMBL2155063":
            raise ValueError("Missing master measurement " + identity)
        if m:
            nM = float(m["raw_value"]) * {"nM": 1, "uM": 1000}[m["unit"]]
            if (m["endpoint"] != r["endpoint"] or m["target"] != r["target"]
                    or m["relation"] != "=" or not math.isclose(nM, r["nM"])
                    or not math.isclose(float(m["p_value"]), r["observed_pK"], abs_tol=1e-8)):
                raise ValueError("Measurement mismatch " + identity)
            if r["sd_nM"] is not None and (
                    m["error_kind"] != "SD" or float(m["raw_error"]) != r["sd_nM"]):
                raise ValueError("Measurement error mismatch " + identity)
        links[identity] = dict(target=r["target"], historical_assay=r["assay"], pH=r["pH"],
            compound=ligand, endpoint=r["endpoint"], historical_nM=r["nM"],
            measurement_id=identity if m else "", tier=m["tier"] if m else "historical_extension_only")
    return [links[k] for k in sorted(links)]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("repo", "original", "fresh", "output"):
        p.add_argument(key, type=Path)
    p.add_argument("--master", type=Path, default=HERE.parent / "measurements.csv")
    args = p.parse_args()
    plan = json.loads((HERE / "protocol.json").read_text())
    runs, seeds, certificates = collect(args.repo, args.original, args.fresh, plan)
    compounds, pairs, metrics, contrasts = summarize(seeds)
    _, _, scaffolds, _ = summarize(seeds, GROUP + ("scaffold",))
    failures = failed_observers(args.fresh, identities(args.repo))
    costs = cost_summary(runs)
    links = link_measurements(compounds, args.master)
    args.output.mkdir(exist_ok=True, parents=True)
    for name, data in (("processes.csv.gz", runs), ("seeds.csv.gz", seeds),
                       ("compounds.csv.gz", compounds), ("pairs.csv.gz", pairs), ("metrics.csv", metrics),
                       ("costs.csv", costs), ("failed_observers.csv", failures), ("observer_certification.csv", certificates), ("measurement_links.csv", links), ("paired_contrasts.csv.gz", contrasts), ("scaffold_metrics.csv.gz", scaffolds)):
        write(args.output / name, data)


if __name__ == "__main__":
    main()
