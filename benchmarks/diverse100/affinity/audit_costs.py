"""Check native E/G coverage and exact output parity for both independent affinity matrices."""

import argparse
from collections import defaultdict
from contextlib import contextmanager
import csv
import gzip
import hashlib
from itertools import combinations
import json
from pathlib import Path
import re
import sys
import tarfile
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from evaluate_poses import write

STAGES = ("hunt_evals", "second_evals", "explicit_evals")


def data_rows(path):
    with gzip.open(path, "rt") if path.suffix == ".gz" else path.open() as src:
        return list(csv.DictReader(src))


def check(blob, log, meta):
    if hashlib.sha256(blob).hexdigest() != meta["output_sha256"]:
        raise ValueError("Native pool digest mismatch")
    counts = []
    for stage in STAGES:
        values = [
            int(v) for v in re.findall(rb"\b" + stage.encode() + rb"=(\d+)\b", log)
        ]
        val = sum(values) if values else None
        if val != meta[stage]:
            raise ValueError((stage, meta, values))
        counts.append(val)
    return counts


@contextmanager
def unpack(archive):
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        with tarfile.open(archive) as tar:
            tar.extractall(root, filter="data")
        yield root


def historical(bench, artifacts):
    sources = data_rows(artifacts / "affinity_historical/sources.csv")
    rows = data_rows(artifacts / "affinity_historical/raw_scores.csv.gz")
    for spec in sources:
        name = spec["engine"]
        role = name if name in {"official", "parent", "stable"} else "candidate"
        with unpack(bench / spec["archive"]) as root:
            for r in rows:
                if r["engine"] != name:
                    continue
                identifier = (r["assay"], r["receptor"], r["compound"], int(r["seed"]))
                path = f"outputs/{role}/nominal/{r['receptor']}_{r['compound']}_{r['seed']}"
                meta = json.loads((root / (path + ".json")).read_bytes())
                if (
                    meta["output_sha256"] != r["output_sha256"]
                    or meta["binary_sha256"] != spec["binary_sha256"]
                ):
                    raise ValueError(f"Historical receipt mismatch {path}")
                counts = check(
                    (root / (path + ".pdbqt")).read_bytes(),
                    (root / (path + ".log")).read_bytes(),
                    meta,
                )
                yield (
                    "historical_five",
                    name,
                    identifier,
                    meta["output_sha256"],
                    counts,
                )


def fresh(artifacts):
    for panel in ("new_panel", "nuclear_extension"):
        path = artifacts / "affinity" / panel
        tasks = {
            t["task_id"]: t
            for t in json.loads((path / "freeze.json").read_text())["tasks"]
        }
        for group in ("basic", "history"):
            with unpack(path / group / "raw.tar.xz") as root:
                for member in root.glob("jobs/*/*/receipt.json"):
                    r = json.loads(member.read_bytes())
                    t = tasks[r["task_id"]]
                    identifier = (t["assay"], t["pdb"], t["molecule"], r["seed"])
                    log = (root / r["log"]).read_bytes()
                    if hashlib.sha256(log).hexdigest() != r["log_sha256"]:
                        raise ValueError("Log digest mismatch")
                    counts = check(
                        (root / r["pose"]).read_bytes(),
                        log,
                        dict(**r, output_sha256=r["pose_sha256"]),
                    )
                    yield (
                        "prospective_three",
                        r["engine"],
                        identifier,
                        r["pose_sha256"],
                        counts,
                    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--benchmarks", type=Path, default=HERE.parents[1])
    p.add_argument("--artifacts", type=Path, default=HERE.parent)
    a = p.parse_args()
    a.out.mkdir(exist_ok=True, parents=True)
    datasets = defaultdict(lambda: defaultdict(dict))
    for cohort, e, id_, h, c in [
        *historical(a.benchmarks, a.artifacts),
        *fresh(a.artifacts),
    ]:
        if id_ in datasets[cohort][e]:
            raise ValueError("Duplicate engine/compound/seed key")
        datasets[cohort][e][id_] = (h, c)
    costs = []
    parity = []
    for cohort, maps in datasets.items():
        for name, records in sorted(maps.items()):
            report = dict(cohort=cohort, engine=name, valid_native_outputs=len(records))
            for j, field in enumerate(STAGES):
                valid = [c[j] for _, c in records.values() if c[j] is not None]
                report[field + "_measured"] = len(valid)
                report[field + "_sum"] = sum(valid) if valid else None
            costs.append(report)
        for a1, a2 in combinations(sorted(maps), 2):
            x, y = maps[a1], maps[a2]
            keys = x.keys() & y.keys()
            n = sum(x[k][0] == y[k][0] for k in keys)
            parity.append(
                dict(
                    cohort=cohort,
                    engine_a=a1,
                    engine_b=a2,
                    common=len(keys),
                    all_modes_byte_identical=n,
                    different=len(keys) - n,
                )
            )
    write(a.out / "affinity_counter_coverage.csv", costs)
    write(a.out / "affinity_pool_parity.csv", parity)


if __name__ == "__main__":
    main()
