"""Check that each recovery has the original key and independently evaluate its native pool."""

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
BENCH = HERE.parents[1]
sys.path.insert(0, str(BENCH))
sys.path.insert(0, str(BENCH.parent / "receptor_linkage/aurora"))
from evaluate_poses import evaluate_row, write
from pose_probe import mapped_rmsd
from run import rows, verify_cache
from verify_panel import verify

KEYS = (
    "27b9b17f98bc11128bb8b96dc180f8213ece0b5c1e782629075246a1d2ea4f96",
    "c41f47f70df0158bc91081c02e162b09c1e31f7ea68a8a6c79cc8106356c9248",
    "fd641044ac3cfeea4022768a77c7726e0ded9b4cf5480715c76c434b564e3e08",
)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("stock", "retries", "data", "output"):
        p.add_argument(name, type=Path)
    a = p.parse_args()
    tasks = {t["task_id"]: t for t in rows(BENCH / "panel/tasks.csv")}
    ver = verify(
        a.retries, a.data, None, BENCH / "panel/lock.json", BENCH / "panel/tasks.csv"
    )
    if ver["planned"] != 3 or ver["executed"] != 3:
        raise ValueError("Expected all three registered retry jobs")
    reports = []
    for key in KEYS:
        path = Path("jobs") / key[:2] / key / "receipt.json"
        r = json.loads((a.retries / path).read_bytes())
        old = json.loads((a.stock / path).read_bytes())
        if (
            not verify_cache(a.stock, old)
            or old["status"] != "failed"
            or old["exit_code"] != -9
            or old["timed_out"]
        ):
            raise ValueError("Original failed attempt or log has changed")
        for k in (
            "key",
            "task_id",
            "engine",
            "source_commit",
            "elf_sha256",
            "options",
            "timeout_s",
            "protocol_sha256",
            "receptor_sha256",
            "ligand_sha256",
            "reference_sha256",
            "seed",
            "regime",
        ):
            if old[k] != r[k]:
                raise ValueError(f"Changed signed field {k} in {key}")
        cell, _ = evaluate_row(r, tasks[r["task_id"]], a.data, a.retries, mapped_rmsd)
        report = dict(key=key, task_id=r["task_id"], engine=r["engine"], seed=r["seed"])
        for stage, attempt in [("first", old), ("retry", r)]:
            for field in (
                "status",
                "exit_code",
                "timed_out",
                "cpu_s",
                "wall_s",
                "peak_rss_kib",
                "published_n",
                "pose_sha256",
                "log_sha256",
            ):
                report[stage + "_" + field] = attempt[field]
        for field in (
            "top1_A",
            "best3_A",
            "best5_A",
            "oracle_A",
            "top1_hit",
            "pool_hit",
            "hard_clash_top1",
        ):
            report["retry_" + field] = cell[field]
        reports.append(report)
    write(a.output, reports)
    print(json.dumps(ver, indent=2))


if __name__ == "__main__":
    main()
