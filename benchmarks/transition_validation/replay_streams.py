"""Run the disclosed eight-stream regression on the new native candidate."""
import argparse
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "rebaseline_search"))
from seeds import SEEDS, archive, job, panel


def run(binary, work, out, jobs):
    raw = work / "raw"
    raw.mkdir(parents=True, exist_ok=False)
    specs = [s for s in panel.panel(work / "fixtures") if s[0] == "reciprocal" and s[-2] == 85231]
    tasks = [("candidate", binary.resolve(), raw.resolve(), (*s[:-2], seed, s[-1]))
             for s in specs for seed in SEEDS]
    assert len(tasks) == 80
    with ProcessPoolExecutor(jobs) as pool:
        results = list(pool.map(job, tasks))
    panel.csvfile(work / "cells.csv", [r for r, _ in results])
    panel.csvfile(work / "ranks.csv", [m for _, ranks in results for m in ranks])
    (work / "binary.sha256").write_text(panel.digest(binary) + "\n")
    archive(work, out, len(tasks))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("binary", "work", "out"):
        parser.add_argument(arg, type=lambda x: Path(x).resolve())
    parser.add_argument("--jobs", type=int, default=2)
    run(**vars(parser.parse_args()))
