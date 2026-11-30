"""Recalculate the receptor-frame RMSD distribution from the certified selected coordinate pools."""
import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def calculate(base, inputs, cache):
    sys.path.insert(0, str(base))
    from evaluate_poses import models, references
    from run import sha

    tasks = {t["task_id"]: t for t in csv.DictReader((base / "panel/tasks.csv").open())}
    ranked, cells = [], []
    for path in sorted(cache.glob("jobs/*/*/receipt.json")):
        r = json.loads(path.read_text())
        task = tasks[r["task_id"]]
        label = {k: r[k] for k in ("regime", "task_id", "seed", "engine")}
        errors = []
        if r["status"] == "ok":
            pose = cache / r["pose"]
            if sha(pose) != r["pose_sha256"]:
                raise ValueError(f"Changed coordinate payload {pose}")
            serials, refs = references(inputs / task["reference"])
            for rank, score, xyz in models(pose, serials):
                diff = refs - xyz
                # Keep the receptor frame; minimize only over the prehashed graph maps.
                mse = np.einsum("mij,mij->m", diff, diff) / len(serials)
                value = float(np.sqrt(min(mse)))
                errors.append(value)
                ranked.append(dict(**label, rank=rank, score=score, rmsd_A=value))
            if len(errors) != r["published_n"]:
                raise ValueError(f"Wrong pool length {pose}")
        cells.append(dict(**label, target=task["target"], status=r["status"], modes=len(errors),
                          top1_A=errors[0] if errors else None,
                          best3_A=min(errors[:3]) if errors else None,
                          best5_A=min(errors[:5]) if errors else None,
                          oracle_A=min(errors) if errors else None,
                          regret_A=(errors[0]-min(errors)) if errors else None))
    return pd.DataFrame(cells), pd.DataFrame(ranked)


def compare(raw, previous, regime):
    keys = ["task_id", "seed", "engine", "rank"]
    a = raw.set_index(keys).sort_index()
    b = previous.set_index(keys).sort_index()
    if not a.index.equals(b.index):
        raise ValueError(f"Different modes in {regime}")
    # Saved rank tables use decimal round-trip. The two floating point reductions may also differ in their last bits.
    dif = np.abs(a.rmsd_A - b.rmsd_A)
    if dif.max() > 1e-10 or not np.array_equal(a.score, b.score):
        raise ValueError(f"Independent rank reduction differs on {regime}")
    return {"modes": len(dif), "max_abs_delta_A": float(dif.max())}


def distributions(frame):
    rows = []
    for (regime, seed), chunk in frame.groupby(["regime", "seed"]):
        counts = chunk.groupby("task_id").engine.nunique()
        common = counts.index[counts.eq(11)]
        for engine, e in chunk.groupby("engine"):
            for support, g in (("observed", e), ("11_attempted", e[e.task_id.isin(common)])):
                valid = g[g.status.eq("ok")]
                if valid.empty:
                    continue
                per_target = valid.groupby("target").task_id.transform("size")
                for weighting, w in [("task", np.ones(len(valid))), ("target", 1 / per_target.to_numpy())]:
                    for metric in ("top1_A", "best3_A", "best5_A", "oracle_A", "regret_A"):
                        values = valid[metric].to_numpy()
                        ix = np.argsort(values, kind="stable")
                        cumulative = w[ix].cumsum()
                        xs = values[ix][np.searchsorted(cumulative, cumulative[-1]*np.array([.25,.5,.75,.9,.95]))]
                        rows.append(dict(regime=regime, seed=seed, engine=engine, support=support,
                                         weighting=weighting, metric=metric, attempted=len(g),
                                         valid=len(valid), valid_targets=valid.target.nunique(),
                                         empty=sum(g.status.eq("empty")), failed=sum(g.status.eq("failed")),
                                         timeout=sum(g.status.eq("timeout")),
                                         severe_top1_n=sum(valid.top1_A>5),
                                         mean=float(np.average(values, weights=w)),
                                         q25=xs[0], median=xs[1], q75=xs[2], p90=xs[3], p95=xs[4]))
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("repo", "inputs", "nominal", "native_merge", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    a = parser.parse_args()
    base = a.repo.resolve() / "benchmarks/diverse100"
    a.out.mkdir(exist_ok=True, parents=True)
    nominal, nr = calculate(base, a.inputs, a.nominal)
    native, hr = calculate(base, a.inputs, a.native_merge / "stock")
    prior = pd.read_csv(base / "structural/results/ranks.csv.gz")
    h = pd.read_csv(a.native_merge / "ranks.csv.gz")
    inventory = pd.read_csv(a.native_merge / "inventory.csv.gz")
    # Every raw attempt including smoke and repeats has its own integer; compare only to selected first attempts.
    ids = inventory.primary_attempt.dropna().astype(int)
    checks = {"nominal": compare(nr, prior[prior.regime.eq("nominal")], "nominal"),
              "native": compare(hr, h[h.attempt.isin(ids)], "native")}
    full = pd.concat([nominal, native], ignore_index=True)
    full.sort_values(["regime","seed","engine","task_id"]).to_csv(
        a.out / "cell_errors.csv.gz", compression={"method":"gzip","mtime":0}, index=False)
    distributions(full).to_csv(a.out / "distributions.csv", float_format="%.9g", index=False)
    (a.out / "rank_checks.json").write_text(json.dumps(checks, indent=2) + "\n")


if __name__ == "__main__":
    main()
