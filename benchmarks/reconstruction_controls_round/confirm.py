"""One independent 48-run confirmation; retain the original CPU targets and caps."""

import argparse
import json
import os
from pathlib import Path
import resource
import tarfile
import time
from time_panel import HERE, expand_cost as cost

OUT = HERE / "confirmation"
SEEDS = (291251, 291257)


def check():
    original = json.loads((HERE / "cost/discovery.json").read_text())
    cells = cost.panel.read(OUT / "cells.csv")
    assert len(cells) == 48
    assert cost.confirmation(cells, original, SEEDS) == json.loads(
        (OUT / "confirmation.json").read_text()
    )
    assert cost.panel.verify(OUT, len(cells)) == json.loads(
        (OUT / "verification.json").read_text()
    )


def run(work, bins, candidate):
    work.mkdir(parents=True, exist_ok=False)
    OUT.mkdir(exist_ok=False)
    raw = work / "raw"
    raw.mkdir()
    core = max(os.sched_getaffinity(0))
    os.sched_setaffinity(0, {core})
    clock = time.monotonic()
    cpu = time.process_time()
    cost.timing.DIRECTIONS = cost.DIRECTIONS
    fixtures = cost.timing.fixture_specs(work / "fixtures")
    sources = {
        a: (candidate if a == "candidate" else bins / a / "vina") for a in cost.ARMS
    }
    actual = {a: cost.panel.engine.digest(p) for a, p in sources.items()}
    orig = json.loads((HERE / "cost/context.json").read_text())
    assert actual == orig["binary_sha256"] and core == orig["core"]
    cost.write_json(
        OUT / "context.json",
        dict(
            core=core,
            binary_sha256=actual,
            load=os.getloadavg(),
            prep_wall_s=time.monotonic() - clock,
            prep_cpu_s=time.process_time() - cpu,
            peak_prep_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        ),
    )
    frozen = json.loads((HERE / "cost/discovery.json").read_text())
    records, ranks = [], []
    for seed in SEEDS:
        for direction, setting in frozen.items():
            for arm, cap in setting["caps"].items():
                for i in range(3):
                    spec = (f"budget{i}-{cap}", *fixtures[direction], seed, cap)
                    row, points = cost.panel.run_cell((arm, sources[arm], raw, spec))
                    records.append(row)
                    ranks.extend(points)
    cost.panel.engine.csvfile(OUT / "cells.csv", records)
    cost.panel.engine.csvfile(OUT / "ranks.csv", ranks)
    cost.write_json(
        OUT / "confirmation.json", cost.confirmation(records, frozen, SEEDS)
    )
    with tarfile.open(OUT / "raw.tar.xz", "w:xz") as tar:
        for path in sorted(raw.iterdir()):
            tar.add(path, arcname=path.name)
    cost.write_json(OUT / "verification.json", cost.panel.verify(OUT, len(records)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--run",
        nargs=3,
        type=lambda p: Path(p).resolve(),
        metavar=("WORK", "BASE", "CANDIDATE"),
    )
    args = parser.parse_args()
    if args.run:
        run(*args.run)
    check()
