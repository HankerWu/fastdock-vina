"""Seal immutable local increments and replay their union with the frozen native29 matrices."""
import argparse
import csv
import json
import re
import subprocess
import sys
import tempfile
from collections import Counter
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

from empirical import calculate, distributions
from budget_interaction import analyze
from common_k import compute as compare_common_k
from component_sensitivity import compute as component_intervals


def files(root):
    return {p.parent.name:p for p in root.glob("jobs/*/*/receipt.json")
            if re.fullmatch("[a-f0-9]{64}", p.parent.name)}


def seal(work, publication, pack, link_receipt):
    raw = publication / "raw"
    raw.mkdir(exist_ok=True)
    included = set()
    for label in sorted(raw.glob("batch-*")):
        keys = json.loads((label / "keys.json").read_text())
        if included.intersection(keys):
            raise ValueError("Overlapping local batches")
        included.update(keys)
    paths = files(work / "new")
    fresh = sorted(paths.keys() - included)
    if not fresh:
        return
    with tempfile.TemporaryDirectory(dir=raw) as temporary:
        root = Path(temporary)
        selected = root / "linked"
        selected.mkdir()
        for k in fresh:
            link_receipt(paths[k], selected)
        out = root / "sealed"
        pack(selected, out, shard_size=180000)
        (out/"keys.json").write_text(json.dumps(fresh,indent=2)+"\n")
        out.rename(raw / f"batch-{len(included):03d}-{len(included)+len(fresh):03d}")


def paired_effects(frame):
    out = []
    for seed, group in frame.groupby("seed"):
        for metric in ("top1_A","best3_A","best5_A","oracle_A","regret_A"):
            pivot = group.pivot(index=["target","task_id"], columns="engine", values=metric)
            for a, b in combinations(pivot.columns, 2):
                delta = (pivot[a]-pivot[b]).dropna()
                target = delta.groupby(level="target").mean()
                if not len(target):
                    continue
                draws = np.random.default_rng(20261130).integers(len(target),size=(2000,len(target)))
                lo, hi = np.quantile(target.to_numpy()[draws].mean(axis=1), [.025,.975])
                for study, reference, sign in ((a,b,1),(b,a,-1)):
                    out.append(dict(seed=seed,engine=study,comparator=reference,metric=metric,
                                    eligible_tasks=len(delta),targets=len(target),mean_delta=sign*target.mean(),
                                    lo95=lo if sign==1 else -hi,hi95=hi if sign==1 else -lo,
                                    improved=int((sign*delta < -1e-9).sum()),worse=int((sign*delta > 1e-9).sum()),
                                    tied=int((abs(delta)<=1e-9).sum())))
    return pd.DataFrame(out)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=("seal","replay"))
    for name in ("repo","merge","inputs","publication"):
        p.add_argument("--"+name, type=Path, required=True)
    p.add_argument("--work", type=Path)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    d = a.repo.resolve() / "benchmarks/diverse100"
    sys.path[:0] = [str(d/"native_extension/hosted"), str(d/"native_extension"), str(d)]
    import merge
    from archive_runs import pack, restore
    from checkpoint import link_receipt

    if a.action == "seal":
        if a.work is None:
            raise ValueError("Supply the live working directory")
        seal(a.work, a.publication, pack, link_receipt)
        return
    if a.out is None:
        raise ValueError("Supply a fresh report directory")
    a.out.mkdir(parents=True,exist_ok=False)
    registered = {r["key"]:r for r in json.loads((a.publication/"plan.json").read_text())}
    inventory = pd.read_csv(a.merge/"inventory.csv.gz").set_index("key")
    todo = inventory[inventory.status.eq("pending")]
    selected = set(todo.index[todo.index.isin(registered)])
    if len(registered) != 170 or set(registered) != selected:
        raise ValueError("Unexpected or overlapping native29 recipes")
    for i, (key,row) in enumerate(inventory.iterrows()):
        if key in registered and registered[key] != dict(shard=i%32, task=row.task_id, engine=row.engine,
                                                        seed=int(row.seed), key=key):
            raise ValueError("Local plan label does not match the immutable native schedule")
        if key in registered and i%32 not in (22,26):
            raise ValueError("Local cell outside provision-failed shards")
    tasks, recipes = merge.recipes(a.merge/"stock", a.inputs)
    with tempfile.TemporaryDirectory() as t:
        tmp = Path(t)
        smoke = tmp/"smoke"
        restore(smoke, a.publication/"smoke/smoke_raw")
        sm = merge.verified(smoke, recipes)
        checks = json.loads((a.publication/"smoke/smoke.json").read_text())
        original = pd.read_csv(a.merge/"attempts.csv.gz")
        matrix = original[original.phase.eq("matrix")].set_index("attempt")
        prior = matrix.loc[inventory.primary_attempt.dropna().astype(int)]
        sm_info = {r["key"]:r for r in checks["rows"]}
        if len(sm) != 11 or sm.keys() != sm_info.keys():
            raise ValueError("Wrong smoke union")
        for k,r in sm.items():
            old = prior[prior.key.eq(k)].iloc[0]
            check = sm_info[k]
            if not (check["passed"] and r["task_id"] == merge.FIXTURE and r["seed"]==410017
                    and r["status"] == old.status == "ok" and r["host"]==checks["host"]
                    and r["pose_sha256"] == old.pose_sha256 == check["observed"] == check["original"]):
                raise ValueError(f"Smoke changed in {k}")
        cache = tmp / "rows"
        seen = set()
        for batch in sorted((a.publication/"raw").glob("batch-*")):
            keys = set(json.loads((batch/"keys.json").read_text()))
            if seen.intersection(keys) or not keys <= registered.keys() or len(keys)!=json.loads((batch/"archive.json").read_text())["records"]:
                raise ValueError("Invalid increment")
            restore(cache, batch)
            seen.update(keys)
        rr = merge.verified(cache, recipes)
        if rr.keys()!=seen or any(r["host"]!=checks["host"] for r in rr.values()):
            raise ValueError("Invalid host or receipt set")
        receipt_list = cache / "runs.jsonl"
        receipt_list.write_text("".join(json.dumps(rr[k], sort_keys=True) + "\n" for k in sorted(rr)))
        subprocess.run([sys.executable, d/"check_pose_geometry.py", d/"panel/tasks.csv", a.inputs,
                        receipt_list, a.out/"new_geometry"], check=True)
        supplemental, modes = calculate(d, a.inputs, cache)
        if len(supplemental) != len(seen):
            raise ValueError("Incorrect coordinate coverage")
        pri = prior.copy().reset_index()
        fields = list(supplemental.columns)
        union = pd.concat([pri[fields], supplemental], ignore_index=True)
        if union.duplicated(["engine","seed","task_id"]).any():
            raise ValueError("More than one first attempt for the same cell")
        desc = {"original_observed":len(prior), "supplemental":len(rr), "merged_observed":len(union),
                "planned":len(inventory), "pending":len(inventory)-len(union),
                "local_by_shard":dict(Counter(registered[k]["shard"] for k in seen)),
                "status":union.status.value_counts().to_dict(), "local_status":dict(Counter(r["status"] for r in rr.values())),
                "local_host": checks["host"], "smoke_coordinate_matches": len(sm)}
        (a.out/"summary.json").write_text(json.dumps(desc, indent=2, sort_keys=True)+"\n")
        for name, frame in (("new_ranks",modes),("new_cells",supplemental)):
            frame.to_csv(a.out/(name+".csv.gz"),index=False,compression={"method":"gzip","mtime":0})
        paired_effects(union).to_csv(a.out/"combined_native_pairs.csv",float_format="%.9g",index=False)
        distributions(union).to_csv(a.out/"combined_distributions.csv",float_format="%.9g",index=False)
        old_cells = pd.read_csv(d/"structural/results/cells.csv.gz")
        both_regimes = pd.concat([union,old_cells[old_cells.regime.eq("nominal")]],ignore_index=True)
        component_intervals(both_regimes,d).to_csv(a.out/"combined_component_intervals.csv",float_format="%.9g",index=False)
        paired = analyze(both_regimes)
        paired.to_csv(a.out/"combined_budget_interaction.csv",float_format="%.9g",index=False)
        published_ranks = pd.read_csv(a.merge/"ranks.csv.gz")
        selected_ids = inventory.primary_attempt.dropna().astype(int)
        all_modes = pd.concat([published_ranks[published_ranks.attempt.isin(selected_ids)], modes], ignore_index=True)
        nominal_ranks = pd.read_csv(d/"structural/results/ranks.csv.gz")
        compare_common_k(all_modes, nominal_ranks, pd.read_csv(d/"panel/tasks.csv").set_index("task_id"), a.out)
        costs = [{k:r.get(k) for k in ("key","source_commit","elf_sha256","engine","seed","task_id","status","pose_sha256",
                   "hunt_evals","second_evals","explicit_evals","cpu_s","wall_s","peak_rss_kib")} for r in rr.values()]
        pd.DataFrame(costs).to_csv(a.out/"new_work.csv",index=False)


if __name__ == "__main__":
    main()
