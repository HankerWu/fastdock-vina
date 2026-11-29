"""Check passive upstream counters against entire native pools from the six-engine experiment."""

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "reconstruction_controls_round"))
import cost_counts

cost_counts.OUT = HERE / "cost"


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=("collect", "check"))
    p.add_argument("paths", nargs="*", type=lambda x: Path(x).resolve())
    a = p.parse_args()
    if a.action == "collect":
        cost_counts.collect(*a.paths)
    cost_counts.check()
    identities = json.loads((cost_counts.OUT / "upstream_observers.json").read_text())
    assert identities == json.loads(
        (HERE.parent / "transition_validation/counters/binaries.json").read_text()
    )
