"""Discover on a new seed and confirm the frozen CPU budget independently."""

import argparse
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "rebaseline_validation"))
import expand_cost

params = dict(discovery_seed=291101, seeds=(291103, 291107))
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("run", "check"))
    parser.add_argument("paths", nargs="*", type=lambda p: Path(p).resolve())
    args = parser.parse_args()
    if args.action == "run":
        work, bins, candidate = args.paths
        expand_cost.run(work, HERE / "cost", bins, candidate, **params)
    else:
        expand_cost.check(HERE / "cost", **params)
