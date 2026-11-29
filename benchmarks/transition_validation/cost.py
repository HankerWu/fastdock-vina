"""Apply the existing matched-CPU design on fresh calibration and confirmation seeds."""
import argparse
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "rebaseline_validation"))
import expand_cost


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    run = sub.add_parser("run")
    for name in ("work", "out", "bins", "candidate"):
        run.add_argument(name, type=Path)
    sub.add_parser("check").add_argument("out", type=Path)
    args = vars(parser.parse_args())
    args.update(discovery_seed=190111, seeds=(190121, 190147))
    {"run": expand_cost.run, "check": expand_cost.check}[args.pop("action")](**args)


if __name__ == "__main__":
    main()
