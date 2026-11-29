"""Run the reciprocal factorial controls at the ten registered seeds."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "rebaseline_search"))
from fixed import execute_cell, panel
from seeds import SEEDS, archive


def run(arm, binary, work, out, jobs):
    raw = work / "raw"
    raw.mkdir(parents=True, exist_ok=False)
    specs = []
    for cell in panel.panel(work / "fixtures"):
        if cell[0] != "reciprocal" or cell[-2] != 85231:
            continue
        for seed in ([85231, 85237] if arm == "converse" else []) + SEEDS:
            specs.append((*cell[:-2], seed, cell[-1]))
    assert len(specs) == (100 if arm == "converse" else 80)
    role = "preimage" if arm == "converse" else "quenched"
    with ProcessPoolExecutor(jobs) as pool:
        results = list(
            pool.map(execute_cell, [(role, binary, raw, cell) for cell in specs])
        )
    panel.csvfile(work / "cells.csv", [r for r, _ in results])
    panel.csvfile(work / "ranks.csv", [m for _, ranks in results for m in ranks])
    (work / "binary.sha256").write_text(panel.digest(binary) + "\n")
    archive(work, out, len(specs))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("arm", choices=["quenched", "converse"])
    for arg in ("binary", "work", "out"):
        p.add_argument(arg, type=lambda x: Path(x).resolve())
    p.add_argument("--jobs", type=int, default=2)
    run(**vars(p.parse_args()))
