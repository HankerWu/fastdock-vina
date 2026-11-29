"""Preserve primary CRBN preparation losses and secondary structural outcomes."""

import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent


def rows(fields):
    versions = json.loads(
        (BENCH / "landscape_reconstruction/comparison/builds.json").read_text()
    )["versions"]
    sources = {a: v["revision"] for a, v in versions.items()}
    sources["de"] = sources["candidate"]
    sources.update(
        candidate="ceb7f9107c9851093098f4f4cd7285e9d3f78eed",
        detached="cc85dafd6392ed11a6e17c0adfb85183b80aa8bb",
        blind="844e23c5cf4cf22dd05939b7156dc4f4f80b6255",
    )
    results = []
    with (HERE / "topology/summary.csv").open() as f:
        for r in csv.DictReader(f):
            if r["target"] != "CRBN":
                continue
            base = dict(
                round_source=sources["candidate"],
                engine_source=sources[r["arm"]],
                role=r["arm"],
                target="CRBN",
                task="pose",
                planned=4,
            )
            fail = dict(
                base,
                cohort="CRBN_primary_" + r["cohort"],
                observed=0,
                evidence_file="benchmarks/scout_transfer/preparation.csv",
            )
            tested = dict(
                base,
                cohort="CRBN_topology_" + r["cohort"],
                observed=r["valid"],
                mean_top1_A=r["mean_first"],
                median_top1_A=r["median"],
                p95_A=r["p95"],
                mean_best5_A=r["mean_best5"],
                mean_oracle_A=r["mean_best"],
                mean_regret_A=r["mean_regret"],
                cpu_s=r["cpu_s"],
                wall_s=r["wall_s_sum"],
                evidence_file="benchmarks/scout_transfer/topology/summary.csv",
            )
            for entry in (fail, tested):
                results.append({field: str(entry.get(field, "")) for field in fields})
    with (HERE / "assay/assays.csv").open() as f:
        for r in csv.DictReader(f):
            entry = dict(
                round_source=sources["candidate"],
                engine_source=sources[r["arm"]],
                role=r["arm"],
                target="CRBN",
                task="affinity",
                cohort="CRBN_nominal_enriched_d3",
                assay=r["group"],
                receptor="4TZ4",
                observed=r["n"],
                planned=r["n"],
                rho=r["rho"],
                tau_b=r["tau_b"],
                correct_3x=r["correct_3x"],
                pairs_3x=r["pairs_3x"],
                evidence_file="benchmarks/scout_transfer/assay/assays.csv",
            )
            results.append({field: str(entry.get(field, "")) for field in fields})
    return results
