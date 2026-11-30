"""Separately replay upstream defaults and nominal flags with source-specific counter observers."""

import argparse
import json
import re
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "diverse100"))
from run import NOMINAL, native, sha


def run(a):
    plan = json.loads((a.work / "freeze.json").read_text())
    identities = json.loads(
        (HERE.parents[2] / "transition_validation/counters/binaries.json").read_text()
    )

    def observe(job):
        t, arm, regime = job
        dest = a.work / "observers" / f"{regime}.{t['task_id']}.{arm}.410017"
        dest.mkdir(parents=True, exist_ok=True)
        exe = (a.bin_dir / identities[arm]).resolve()
        assert sha(exe) == identities[arm]
        raw = dest / "pose.pdbqt"
        opt = [
            v
            for k in ("center", "size")
            for x in "xyz"
            for v in ("--" + k + "_" + x, str(t[k + "_" + x]))
        ]
        cmd = [
            str(exe),
            "--receptor",
            str(a.work / "inputs" / t["receptor"]),
            "--ligand",
            str(a.work / "inputs" / t["ligand"]),
            *opt,
            "--seed",
            "410017",
            "--cpu",
            "1",
            *([] if regime == "native" else NOMINAL),
            "--out",
            str(raw),
        ]
        spec = native(cmd, dest, 900)
        log = (dest / "native.log").read_text()
        counts = {
            k: [int(v) for v in re.findall(r"\b" + k + r"=(\d+)", log)]
            for k in ("hunt_evals", "second_evals", "explicit_evals")
        }
        assert list(map(len, counts.values())) == (
            [8, 8, 1] if regime == "native" else [3, 3, 1]
        )
        receipt = dict(
            cmd=cmd,
            regime=regime,
            engine=arm,
            task_id=t["task_id"],
            seed=410017,
            observer_sha256=identities[arm],
            pool_sha256=sha(raw),
            log_sha256=sha(dest / "native.log"),
            counts={k: sum(v) for k, v in counts.items()},
            **spec,
        )
        (dest / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")

    jobs = [
        (t, arm, g)
        for arm in ("official", "parent")
        for g in ("native", "nominal")
        for t in plan["tasks"]
    ]
    with ThreadPoolExecutor(a.workers) as pool:
        list(pool.map(observe, jobs))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("work", type=Path)
    p.add_argument("bin_dir", type=Path)
    p.add_argument("--workers", type=int, default=3)
    a = p.parse_args()
    a.work = a.work.resolve()
    run(a)
