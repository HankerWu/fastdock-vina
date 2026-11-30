"""Incremental experimental-affinity rows for the cumulative ledger."""
import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROUND = "7a2fdb3c23663cfb4a3cfad001c65062ff514958"


def rows(fields):
    paths = (HERE / "native/results/metrics.csv", HERE / "native/folr2_transfer/results/core_metrics.csv")
    engines = json.loads((HERE / "native/protocol.json").read_text())["arms"]
    results = []
    for path in paths:
        with path.open() as stream:
            observations = list(csv.DictReader(stream))
        for obs in observations:
            # The archived, two-seed results already have their own ledger rows.
            if obs["cohort"] == "archive":
                continue
            arm = obs["arm"]
            row = dict(round_source=ROUND, role="candidate" if arm=="halton" else arm,
                       engine_source=engines[arm]["source"], task="affinity",
                       cohort="seed89513_" + obs["budget"], target=obs["target"],
                       assay=f"{obs['assay']} direct pH {obs['pH']}", receptor=obs["receptor"],
                       planned=obs["total_ligands"], observed=obs["ligands"], rho=obs["rho"],
                       tau_b=obs["tau_b"], correct_3x=obs["threefold_correct"],
                       pairs_3x=obs["threefold_pairs"], evidence_file=str(path.relative_to(HERE.parents[1])))
            results.append({k: row.get(k,"") for k in fields})
    return results
