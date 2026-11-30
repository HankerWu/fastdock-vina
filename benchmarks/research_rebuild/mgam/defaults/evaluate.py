"""Archive replay, paired nominal-vs-default coordinates, and separate observer certification."""

import argparse
import hashlib
import json
import re
import sys
import tarfile
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "diverse100"))
from evaluate_poses import evaluate_row


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def evaluate(upstream_archive, new_archive, out):
    out.mkdir(parents=True, exist_ok=True)
    cells = []
    ranks = []
    observers = []
    with tempfile.TemporaryDirectory() as tmp:
        original, external = (Path(tmp) / n for n in ("nominal", "native"))
        for bundle, dest in ((upstream_archive, original), (new_archive, external)):
            with tarfile.open(bundle) as f:
                f.extractall(dest, filter="data")
        plan = json.loads((original / "freeze.json").read_text())
        grouped = {}
        for task in plan["tasks"]:
            ref = json.loads((original / "inputs" / task["reference"]).read_text())
            for arm in ("official", "parent", "stable", "halton"):
                for regime, base in (("nominal", original), ("native", external)):
                    tag = ".".join((regime, task["task_id"], arm, "410017"))
                    raw = base / "raw"
                    receipt = json.loads((raw / (tag + ".json")).read_text())
                    log = raw / (tag + ".log")
                    assert (
                        receipt["task"] == task
                        and receipt["arm"] == arm
                        and receipt["log_sha256"] == sha(log)
                    )
                    for name, h in receipt["inputs"].items():
                        assert sha(original / "inputs" / name) == h
                    filename = tag + ".pdbqt"
                    run = dict(
                        receipt, engine=arm, pose=filename, task_id=task["task_id"]
                    )
                    if arm in ("official", "parent"):
                        sub = external / "observers" / tag
                        ob = json.loads((sub / "receipt.json").read_text())
                        expected_source = json.loads(
                            (
                                HERE.parents[2]
                                / "transition_validation/counters/binaries.json"
                            ).read_text()
                        )[arm]
                        assert ob["observer_sha256"] == expected_source and ob[
                            "log_sha256"
                        ] == sha(sub / "native.log")
                        same = (
                            ob["pool_sha256"] == receipt["pose_sha256"]
                            and ob["exit_code"] == 0
                        )
                        assert (
                            same and sha(sub / "pose.pdbqt") == receipt["pose_sha256"]
                        )
                        text = (sub / "native.log").read_text()
                        counts = {
                            k: sum(map(int, re.findall(r"\b" + k + r"=(\d+)", text)))
                            for k in ("hunt_evals", "second_evals", "explicit_evals")
                        }
                        assert counts == ob["counts"]
                        run["counters"] = counts
                        observers.append(
                            dict(
                                tag=tag,
                                pair_sha256=ob["pool_sha256"],
                                **counts,
                                observer_cpu_s=ob["cpu_s"],
                                observer_wall_s=ob["wall_s"],
                                observer_peak_rss_kib=ob["peak_rss_kib"],
                            )
                        )
                    cell, poses = evaluate_row(
                        run,
                        task,
                        original / "inputs",
                        raw,
                        lambda x, y: np.sqrt(
                            ((y - x) ** 2).sum(axis=2).mean(axis=1).min()
                        ),
                    )
                    # Independent receptor-frame/heavy-serial replay, cross-checking the native parser.
                    if poses:
                        for p, block in zip(
                            poses,
                            (raw / filename).read_text().split("ENDMDL")[:-1],
                            strict=True,
                        ):
                            xyz = {
                                int(l[6:11]): np.array(
                                    [float(l[i : i + 8]) for i in (30, 38, 46)]
                                )
                                for l in block.splitlines()
                                if l.startswith(("ATOM", "HETATM"))
                            }
                            e = min(
                                np.linalg.norm(
                                    np.asarray([xyz[i] for i in ref["serials"]]) - v
                                )
                                / np.sqrt(len(ref["serials"]))
                                for v in ref["references"]
                            )
                            assert abs(e - p["rmsd_A"]) < 1e-10
                    cells.append(cell)
                    ranks.extend(poses)
                    grouped[task["task_id"], arm, regime] = poses
    c = pd.DataFrame(cells)
    r = pd.DataFrame(ranks)
    c.to_csv(out / "cells.csv", index=False)
    r.to_csv(out / "ranks.csv", index=False)
    pd.DataFrame(observers).to_csv(out / "observers.csv", index=False)
    pairs = []
    summary = []
    for (task, arm), g in c.groupby(["task_id", "engine"], sort=True):
        a = g[g.regime == "native"].iloc[0]
        b = g[g.regime == "nominal"].iloc[0]
        row = dict(
            task_id=task,
            engine=arm,
            n_native=int(a.modes),
            n_nominal=int(b.modes),
            native_status=a.status,
            nominal_status=b.status,
        )
        for k in (
            "top1_A",
            "best3_A",
            "best5_A",
            "oracle_A",
            "regret_A",
            "cpu_s",
            "wall_s",
            "peak_rss_kib",
            "hunt_evals",
            "second_evals",
            "explicit_evals",
        ):
            row["delta_" + k] = a[k] - b[k]
        n = min(a.modes, b.modes)
        for k in ("native", "nominal"):
            p = grouped[task, arm, k]
            row["first_near_rank_" + k] = next(
                (v["rank"] for v in p if v["rmsd_A"] <= 2), None
            )
            row["near_modes_" + k] = sum(v["rmsd_A"] <= 2 for v in p)
            row["oracle_rank_" + k] = (
                min(p, key=lambda v: v["rmsd_A"])["rank"] if p else None
            )
            row["common_k_" + k] = min((v["rmsd_A"] for v in p[:n]), default=None)
        row["common_k"] = n
        row["delta_common_k"] = (
            row["common_k_native"] - row["common_k_nominal"] if n else None
        )
        pairs.append(row)
    for (regime, arm), g in c.groupby(["regime", "engine"], sort=True):
        good = g[g.status == "ok"]
        row = dict(
            regime=regime,
            engine=arm,
            planned=len(g),
            valid=len(good),
            empty=int((g.status == "empty").sum()),
            failed=int(g.status.isin(["failed", "timeout"]).sum()),
            hard_clashes=int(good.hard_clash_top1.sum()),
            top_over5=int((good.top1_A > 5).sum()),
            top_over10=int((good.top1_A > 10).sum()),
            n_modes=int(good.modes.sum()),
            cpu_s=g.cpu_s.sum(),
            wall_s=g.wall_s.sum(),
            peak_rss_kib=g.peak_rss_kib.max(),
        )
        for k in ("hunt_evals", "second_evals", "explicit_evals"):
            row[k] = int(g[k].sum()) if g[k].notna().all() else None
        for k in ("top1_A", "best3_A", "best5_A", "oracle_A", "regret_A"):
            row[k + "_mean"] = good[k].mean()
        for q in (0.25, 0.5, 0.75, 0.90, 0.95):
            row[f"top1_P{int(q * 100)}_A"] = good.top1_A.quantile(q)
        summary.append(row)
    pd.DataFrame(pairs).to_csv(out / "paired.csv", index=False)
    pd.DataFrame(summary).to_csv(out / "summary.csv", index=False)
    print(
        json.dumps(
            dict(
                native_attempts=int((c.regime == "native").sum()),
                nominal_attempts=int((c.regime == "nominal").sum()),
                native_modes=int((r.regime == "native").sum()),
                certified_observers=len(observers),
            ),
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for k in ("original", "new", "out"):
        p.add_argument(k, type=Path)
    a = p.parse_args()
    evaluate(a.original, a.new, a.out)
