"""Run the registered two-family transfer and same-machine timing checks."""

import sys
from pathlib import Path

BENCH = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BENCH / "rebaseline_validation"))
import external_panel

external_panel.PAIRS = {
    "KIF11": [("1Q0B", "NAT"), ("2WOG", "ZZD")],
    "PDE6D": [("5ML3", "DL3"), ("7PAE", "O7T")],
}
external_panel.ACCESSIONS = {"KIF11": "P52732", "PDE6D": "O43924"}
external_panel.SEEDS = (290311, 290317, 290327, 290341)

if __name__ == "__main__":
    if sys.argv[1] in ("cost", "check-cost"):
        sys.path.insert(0, str(BENCH / "rebaseline_validation"))
        import expand_cost

        params = dict(discovery_seed=290347, seeds=(290351, 290359))
        if sys.argv[1] == "cost":
            work, result, bins, candidate = map(Path, sys.argv[2:])
            expand_cost.run(work, result, bins, candidate, **params)
        else:
            expand_cost.check(Path(sys.argv[2]), **params)
    else:
        external_panel.main()
