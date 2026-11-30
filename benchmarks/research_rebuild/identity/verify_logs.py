"""Read process logs, compare stage counts, and authenticate stored PDBQT outputs."""

import argparse
import csv
import hashlib
import json
import re
import tarfile
from pathlib import Path


def digest(data):
    return hashlib.sha256(data).hexdigest()


def counts(log):
    traces = [l for l in log.splitlines() if l.startswith("Search trajectory:")]
    assert len(traces) == 3
    totals = {
        k: sum(int(re.search(r"\b" + k + r"=(\d+)", l)[1]) for l in traces)
        for k in ("hunt_evals", "second_evals")
    }
    summary = next(l for l in log.splitlines() if l.startswith("Search counters:"))
    totals["explicit_evals"] = int(re.search(r"\bexplicit_evals=(\d+)", summary)[1])
    return totals


def verify(out, archive):
    with (out / "cells.csv").open() as f:
        rows = list(csv.DictReader(f))
    with tarfile.open(out / "raw.tar.xz") as bundle:

        def load(name):
            return bundle.extractfile("raw/" + name).read()

        stages = []
        for r in rows:
            stem = r["task_id"] + "." + r["seed"]
            key = r["archive_key"]
            record = json.loads(
                (archive / "jobs" / key[:2] / key / "receipt.json").read_text()
            )
            assert record["source_commit"] == "1c672a8e2ce12c7a16e20172a3315ea5a19c23d8"
            ck = digest(load(stem + ".candidate/pose.pdbqt"))
            assert ck == r["candidate"] == r["stable"] == record["pose_sha256"]
            logs = {}
            logs["candidate"] = counts(load(stem + ".candidate/stdout.log").decode())
            if out.name == "sentinel":
                assert digest(load(stem + ".stable/pose.pdbqt")) == ck
                logs["stable"] = counts(load(stem + ".stable/stdout.log").decode())
            else:
                archived = (archive / record["log"]).read_bytes()
                assert digest(archived) == record["log_sha256"]
                logs["stable"] = counts(archived.decode())
            assert logs["candidate"] == logs["stable"]
            stages.append(
                {"task_id": r["task_id"], "seed": r["seed"], **logs["candidate"]}
            )
    with (out / "stages.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(stages[0]))
        writer.writeheader()
        writer.writerows(stages)
    print(out.name, len(rows), "PDBQT and stage counts verified")


def verify_frozen(path):
    with (path / "frozen.csv").open() as src:
        records = list(csv.DictReader(src))
    with tarfile.open(path / "raw.tar.xz") as archive:
        for r in records:
            key = r["coordinates_input_sha256"]
            prefix = "raw/frozen/" + key + "/"
            assert digest(archive.extractfile(prefix + "pose.pdbqt").read()) == key
            for arm in ("candidate", "stable"):
                data = archive.extractfile(prefix + arm + "/stdout.log").read().decode()
                scores = [
                    line.split(":")[1].strip().split()[0]
                    for line in data.splitlines()
                    if "(kcal/mol)" in line
                ]
                assert len(scores) == 10
                assert " ".join(scores) == r[arm] == r["candidate"] == r["stable"]
    print(path.name, len(records), "all displayed energy components verified")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("archive", type=Path)
    p.add_argument("outputs", nargs="+", type=Path)
    a = p.parse_args()
    for path in a.outputs:
        if (path / "frozen.csv").is_file():
            verify_frozen(path)
        else:
            verify(path, a.archive)
