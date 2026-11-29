"""Compare a fresh 80-cell execution from a clean source build to the candidate."""

import argparse
import csv
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ORIGINAL = HERE / "scout/eight"
FIELDS = (
    "key",
    "status",
    "modes",
    "pool_sha256",
    "hunt_evals",
    "second_evals",
    "explicit_evals",
)


def cells(path):
    with (path / "cells.csv").open() as f:
        return {r["key"]: [r[k] for k in FIELDS] for r in csv.DictReader(f)}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def certificate(output):
    reproduced = cells(output)
    assert len(reproduced) == 80 and reproduced == cells(ORIGINAL)
    for name in ("binary.sha256", "ranks.csv", "verification.json"):
        assert (ORIGINAL / name).read_bytes() == (output / name).read_bytes()
    build = json.loads((HERE / "clean-build.json").read_text())
    reference = json.loads((HERE / "scout-build.json").read_text())
    assert all(
        build[f] == reference[f] for f in ("binary_sha256", "src_tree", "revision")
    )
    assert build["binary_sha256"] == (output / "binary.sha256").read_text().strip()
    return dict(
        source=build["revision"],
        src_tree=build["src_tree"],
        elf=build["binary_sha256"],
        cells=len(reproduced),
        ranks_sha256=digest(output / "ranks.csv"),
        verified=json.loads((output / "verification.json").read_text()),
        signature_sha256=hashlib.sha256(
            json.dumps(reproduced, sort_keys=True).encode()
        ).hexdigest(),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("new_execution", type=Path)
    a = p.parse_args()
    print(json.dumps(certificate(a.new_execution), indent=2))
