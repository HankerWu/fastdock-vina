"""Recompute development-exposed Ki/Kd panels from archived real Vina output and primary labels."""

import argparse
from collections import defaultdict
import csv
from decimal import Decimal
import hashlib
from itertools import combinations
import json
import math
from pathlib import Path
import statistics
import sys
import tarfile
import tempfile

import numpy as np
from scipy.stats import kendalltau, spearmanr
from evaluate_poses import write

RT = 0.00198720425864 * 298.15
SEEDS = (89513, 89527)
STATES = {
    "MAPK14": ["1KV2", "3GCP"],
    "BACE1": ["4DJW", "4GID"],
    "ALK": ["7BTT"],
    "RET": ["7DUA"],
    "TNK2": ["7KP6"],
}


def load(path):
    with path.open() as src:
        return list(csv.DictReader(src))


def sha(blob):
    return hashlib.sha256(blob).hexdigest()


def engines():
    for name in ("official", "parent", "stable"):
        yield (
            name,
            name,
            "round_affinity_nov29/frozen/raw.tar.xz",
            f"reconstruction_controls_round/rebuild/{name}.json",
        )
    yield (
        "mixed_rigid_input",
        "candidate",
        "round_affinity_nov29/frozen/raw.tar.xz",
        "round_search_nov29/candidate-build.json",
    )
    for name, archive, receipt in (
        (
            "differential_evolution",
            "reconstruction_controls_round/fixed",
            "search_reconstruction_round/candidate-build.json",
        ),
        (
            "contraction_restart",
            "round_evaluation/affinity/fixed",
            "exploration_allocation/allocation-build.json",
        ),
        (
            "persistent_local",
            "scout_validation/affinity/fixed",
            "persistent_scout/scout-build.json",
        ),
    ):
        yield name, "candidate", f"{archive}/candidate.tar.xz", receipt


def archive_rows(bench, registry, labels):
    name, role, source, build = registry
    ident = json.loads((bench / build).read_text())
    results, cells = [], {}
    with tarfile.open(bench / source) as tar:
        for row in labels:
            for state in STATES[row["target"]]:
                for seed in SEEDS:
                    key = (
                        row["target"],
                        row["assay"],
                        row["endpoint"],
                        state,
                        row["compound"],
                        seed,
                    )
                    if key in cells:
                        raise ValueError(f"duplicate affinity identity {key}")
                    prefix = f"outputs/{role}/nominal/{state}_{row['compound']}_{seed}"
                    record = json.loads(tar.extractfile(prefix + ".json").read())
                    pose = tar.extractfile(prefix + ".pdbqt").read()
                    if (
                        record["binary_sha256"] != ident["binary_sha256"]
                        or record["cap"] != 12000
                        or sha(pose) != record["output_sha256"]
                        or not record["valid"]
                        or record["exit_status"]
                        or not pose.endswith(b"ENDMDL\n")
                        or (
                            record["target"],
                            record["assay"],
                            record["receptor"],
                            record["seed"],
                        )
                        != (row["target"], row["assay"], state, seed)
                    ):
                        raise ValueError(f"Invalid raw output at {source}:{prefix}")
                    flags = dict(zip(record["command"][1::2], record["command"][2::2]))
                    for flag, expected in (
                        ("--cpu", "1"),
                        ("--exhaustiveness", "2"),
                        ("--num_modes", "9"),
                        ("--energy_range", "100"),
                        ("--max_evals", "12000"),
                        ("--receptor", f"prepared/{state}.pdbqt"),
                        ("--ligand", f"prepared/{row['compound']}.pdbqt"),
                    ):
                        if flags.get(flag) != expected:
                            raise ValueError((source, prefix, flag))
                    lines = pose.splitlines()
                    if lines[0] != b"MODEL 1" or not lines[1].startswith(
                        b"REMARK VINA RESULT:"
                    ):
                        raise ValueError((source, prefix, "missing first rank"))
                    score = Decimal(lines[1].split()[3].decode())
                    if score != Decimal(str(record["top_score"])):
                        raise ValueError((source, prefix, "score mismatch"))
                    cells[key] = score
                    results.append(
                        dict(
                            engine=name,
                            target=row["target"],
                            assay=row["assay"],
                            endpoint=row["endpoint"],
                            receptor=state,
                            compound=row["compound"],
                            seed=seed,
                            value_nM=row["value_nM"],
                            score=score,
                            cpu_s=record["user_s"] + record["sys_s"],
                            wall_s=record["wall_s"],
                            peak_rss_kib=record["maxrss_kib"],
                            output_sha256=sha(pose),
                        )
                    )
    return results, dict(
        engine=name,
        archive=source,
        archive_sha256=sha((bench / source).read_bytes()),
        build_receipt=build,
        commit=ident["revision"],
        tree=ident["src_tree"],
        binary_sha256=ident["binary_sha256"],
        raw_nominal_runs=len(results),
    )


def analyze(rows):
    strata = defaultdict(lambda: defaultdict(list))
    for r in rows:
        k = tuple(r[c] for c in ("engine", "target", "assay", "endpoint", "receptor"))
        strata[k][(r["compound"], Decimal(r["value_nM"]))].append(r["score"])
    grades, pairs = [], []
    for k, compounds in sorted(strata.items()):
        if any(len(v) != 2 for v in compounds.values()):
            raise ValueError(f"Incomplete two-seed aggregate in {k}")
        items = sorted(
            (value, compound, statistics.median(v))
            for (compound, value), v in compounds.items()
        )
        key = dict(zip(("engine", "target", "assay", "endpoint", "receptor"), k))
        gaps, elig = [], []
        for (ka, ca, sa), (kb, cb, sb) in combinations(items, 2):
            if ka == kb:
                continue
            fold, delta = float(kb / ka), float(sb - sa)
            expected = RT * math.log(fold)
            credit = 1 if delta > 0 else 0 if delta < 0 else 0.5
            error = delta - expected
            gaps.append(error)
            if fold >= 3:
                elig.append(credit)
            pairs.append(
                dict(
                    **key,
                    stronger=ca,
                    weaker=cb,
                    fold=fold,
                    score_gap=delta,
                    apparent_assay_gap_kcal_mol=expected,
                    signed_gap_error=error,
                    credit=credit,
                )
            )
        x = [float(v) for v, _, _ in items]
        y = [float(s) for _, _, s in items]
        grades.append(
            dict(
                **key,
                molecules=len(items),
                rho=float(spearmanr(x, y).statistic),
                tau_b=float(kendalltau(x, y).statistic),
                pairs_uncensored=len(gaps),
                pair_gap_mae=float(np.mean(np.abs(gaps))),
                ge3_pairs=len(elig),
                ge3_credit=sum(elig),
                ge3_accuracy=statistics.mean(elig),
            )
        )
    return grades, pairs


def report(grades, runs):
    summary, targets = [], []
    for engine in sorted({r["engine"] for r in grades}):
        g = [r for r in grades if r["engine"] == engine]
        process = [r for r in runs if r["engine"] == engine]
        current = []
        for target in sorted({r["target"] for r in g}):
            subset = [r for r in g if r["target"] == target]
            current.append(
                dict(
                    engine=engine,
                    target=target,
                    strata=len(subset),
                    **{
                        m: statistics.mean(r[m] for r in subset)
                        for m in ("rho", "tau_b", "pair_gap_mae", "ge3_accuracy")
                    },
                )
            )
        targets.extend(current)
        summary.append(
            dict(
                engine=engine,
                targets=len(current),
                strata=len(g),
                runs=len(process),
                correct_ge3=sum(r["ge3_credit"] for r in g),
                n_ge3=sum(r["ge3_pairs"] for r in g),
                **{
                    "target_equal_" + m: statistics.mean(r[m] for r in current)
                    for m in ("rho", "tau_b", "pair_gap_mae", "ge3_accuracy")
                },
                sum_cpu_s=sum(r["cpu_s"] for r in process),
                sum_wall_s=sum(r["wall_s"] for r in process),
                peak_rss_kib=max(r["peak_rss_kib"] for r in process),
            )
        )
    return summary, targets


def paired_targets(summaries, targets):
    paired = []
    for row in summaries:
        for ref in ("official", "parent", "stable"):
            if row["engine"] == ref:
                continue
            for metric in ("ge3_accuracy", "rho", "tau_b", "pair_gap_mae"):
                r = {
                    v["target"]: v[metric]
                    for v in targets
                    if v["engine"] == row["engine"]
                }
                b = {v["target"]: v[metric] for v in targets if v["engine"] == ref}
                vals = [r[t] - b[t] for t in sorted(r.keys() & b.keys())]
                boot = (
                    np.random.default_rng(20261129)
                    .choice(vals, (2000, len(vals)))
                    .mean(axis=1)
                )
                lo, hi = np.percentile(boot, [2.5, 97.5])
                paired.append(
                    dict(
                        engine=row["engine"],
                        baseline=ref,
                        metric=metric,
                        target_blocks=len(vals),
                        mean_target_delta=np.mean(vals),
                        lo95=lo,
                        hi95=hi,
                    )
                )
    return paired


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument(
        "--benchmarks", type=Path, default=Path(__file__).resolve().parent.parent
    )
    a = p.parse_args()
    bench = a.benchmarks.resolve()
    src = bench / "geometry_comparison/affinity"
    sys.path.insert(0, str(bench / "cumulative/affinity"))
    from verify import original_labels

    labels = load(src / "panel.csv")
    with tempfile.TemporaryDirectory() as d, tarfile.open(src / "inputs.tar.xz") as t:
        t.extractall(d, filter="data")
        raw = Path(d) / "raw"
        for name, receipt in json.loads((src / "sources.json").read_text()).items():
            if sha((raw / name).read_bytes()) != receipt["sha256"]:
                raise ValueError(f"Primary source differs: {name}")
        original_labels(raw, labels)
    runs, identities = [], []
    for registry in engines():
        values, ident = archive_rows(bench, registry, labels)
        runs += values
        identities.append(ident)
    grades, pairs = analyze(runs)
    summaries, targets = report(grades, runs)
    paired = paired_targets(summaries, targets)
    dest = a.output
    dest.mkdir(exist_ok=True, parents=True)
    write(dest / "sources.csv", identities)
    write(dest / "strata.csv", grades)
    write(dest / "targets.csv", targets)
    write(dest / "summary.csv", summaries)
    write(dest / "paired.csv", paired)
    # Compact tables: the original raw PDBQTs and timing logs remain in the pinned archives.
    import gzip, io

    for name, table in (("raw_scores", runs), ("signed_gaps", pairs)):
        with (dest / (name + ".csv.gz")).open("wb") as out:
            with gzip.GzipFile(filename="", fileobj=out, mode="wb", mtime=0) as gz:
                with io.TextIOWrapper(gz, encoding="utf-8", newline="") as stream:
                    wr = csv.DictWriter(stream, list(table[0]), lineterminator="\n")
                    wr.writeheader()
                    wr.writerows(table)


if __name__ == "__main__":
    main()
