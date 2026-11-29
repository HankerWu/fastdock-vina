"""Verify the canonical stock bytes and independently sum archived observer log counters."""

import argparse
import csv
import hashlib
import json
import os
import re
import tarfile
from collections import Counter
from pathlib import Path

FIELDS = ("hunt_evals", "second_evals", "explicit_evals")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify(results, stock):
    with (results / "certification.csv").open() as f:
        rows = list(csv.DictReader(f))
    bench = (
        Path(os.environ.get("FASTDOCK_ROOT", Path(__file__).resolve().parents[2]))
        / "benchmarks"
    )
    authenticated = json.loads(
        (bench / "transition_validation/counters/binaries.json").read_text()
    )
    with (bench / "diverse100/engine_lock.csv").open() as f:
        engines = {entry["engine"]: entry for entry in csv.DictReader(f)}
    archive = {}
    with tarfile.open(results / "observer_logs.tar.xz", "r|xz") as t:
        for entry in t:
            if not entry.isfile():
                continue
            key, kind = entry.name.split("/")
            if (key, kind) in archive:
                raise ValueError("duplicate archived member")
            archive[key, kind] = t.extractfile(entry).read()
    for row in rows:
        key = row["key"]
        if row["status"] != "certified":
            if any(row[name] for name in FIELDS):
                raise ValueError("unverified telemetry was published")
            continue
        identity = engines[row["engine"]]
        if (
            row["observer_sha256"] != authenticated[row["engine"]]
            or row["stock_elf_sha256"] != identity["elf_sha256"]
            or row["source_commit"] != identity["commit"]
        ):
            raise ValueError("uncertified source or binary hash " + key)
        receipt = json.loads(
            (stock / "jobs" / key[:2] / key / "receipt.json").read_text()
        )
        if (
            receipt["key"] != key
            or receipt["status"] != "ok"
            or any(
                str(receipt[k]) != row[c]
                for k, c in [
                    ("source_commit", "source_commit"),
                    ("engine", "engine"),
                    ("task_id", "task_id"),
                    ("seed", "seed"),
                    ("elf_sha256", "stock_elf_sha256"),
                ]
            )
        ):
            raise ValueError("stock identity mismatch " + key)
        if (
            len(
                {
                    digest(stock / receipt["pose"]),
                    receipt["pose_sha256"],
                    row["stock_pose_sha256"],
                    row["observer_pose_sha256"],
                }
            )
            != 1
        ):
            raise ValueError("certification hash mismatch " + key)
        log = archive[key, "native.log"]
        if hashlib.sha256(log).hexdigest() != row["log_sha256"]:
            raise ValueError("observer log checksum mismatch")
        options = receipt["options"]
        traj = (
            int(options[options.index("--exhaustiveness") + 1])
            if "--exhaustiveness" in options
            else 8
        )
        for name, n in zip(FIELDS, (traj, traj, 1)):
            hits = re.findall(rb"\b" + name.encode() + rb"=(\d+)", log)
            if len(hits) != n or sum(map(int, hits)) != int(row[name]):
                raise ValueError("stage count mismatch " + key)
    print(dict(Counter(row["status"] for row in rows)))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("results", type=Path)
    p.add_argument("stock", type=Path)
    a = p.parse_args()
    verify(a.results, a.stock)
