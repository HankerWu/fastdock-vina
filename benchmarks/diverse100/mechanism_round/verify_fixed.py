"""Check both native score-only prints on every identical model, then reconstruct the assay strata."""

import argparse
import csv
from decimal import Decimal
import gzip
import json
from pathlib import Path
import tempfile

from fixed_pools import ARMS, BASE, HERE, affinity_archive, metrics, parse, run


def main(root, expected=532):
    with gzip.open(root / "scores.csv.gz", "rt") as src:
        rows = list(csv.DictReader(src))
    with gzip.open(root / "fixed_logs.jsonl.gz", "rt") as src:
        logs = [json.loads(l) for l in src]
    lock = {v["engine"]: v for v in run.rows(BASE / "engine_lock.csv")}
    for row, job in zip(rows, logs, strict=True):
        terms = parse(job["log"])
        if (
            json.loads(row["terms"]) != terms
            or row["static_score"]
            != next(v for k, v in terms.items() if k.startswith("Estimated Free"))
            or row["model_sha256"] != job["coordinate_sha256"]
            or row["scorer_elf"] != lock[row["scorer"]]["elf_sha256"]
            or job["timing"]["exit_code"] != 0
            or job["timing"]["timed_out"]
        ):
            raise ValueError(row)
    for x, y in zip(rows[::2], rows[1::2], strict=True):
        if (x["scorer"], y["scorer"]) != ARMS or x["model_sha256"] != y["model_sha256"]:
            raise ValueError("Scorer pairing disagrees")
    if len(rows) != expected:
        raise ValueError(len(rows))
    assay = [
        dict(**r, engine=r["driver"], score=Decimal(r["static_score"]))
        for r in rows
        if r["type"] == "affinity" and r["scorer"] == ARMS[0]
    ]
    groups, pairs = affinity_archive.analyze(assay)
    with tempfile.TemporaryDirectory() as tmp:
        for name, records in (("affinity_strata", groups), ("affinity_pairs", pairs)):
            file = Path(tmp) / (name + ".csv")
            metrics.write(file, records)
            if file.read_bytes() != (root / file.name).read_bytes():
                raise ValueError(file.name)
    print(
        f"Verified {len(rows)} native prints and {len(assay)} frozen affinity coordinates."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path, default=HERE / "results", nargs="?")
    main(parser.parse_args().results)
