"""Produce this round's verified historical, same-assay and resource-matched ledger rows."""

import csv
import json
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
CANDIDATE = "e54ab53d95ff16f0576901d79d30cc6dc75b8219"
BLIND = "844e23c5cf4cf22dd05939b7156dc4f4f80b6255"


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def rows(fields):
    versions = json.loads(
        (BENCH / "landscape_reconstruction/comparison/builds.json").read_text()
    )["versions"]
    sources = {a: spec["revision"] for a, spec in versions.items()}
    sources.update(differential=sources["candidate"], candidate=CANDIDATE, blind=BLIND)
    result = []

    def append(arm, path, **values):
        record = dict(
            round_source=CANDIDATE,
            role=arm,
            engine_source=sources[arm],
            evidence_file=str(path.relative_to(BENCH.parent)),
            **values,
        )
        result.append({k: str(record.get(k, "")) for k in fields})

    def pose(arm, path, r, cohort):
        append(
            arm,
            path,
            task="pose",
            cohort=cohort,
            target="ALL",
            planned=r["scheduled"],
            observed=r["valid"],
            mean_top1_A=r["mean_first"],
            median_top1_A=r["median"],
            p95_A=r["p95"],
            mean_best5_A=r["mean_best5"],
            mean_oracle_A=r["mean_best"],
            mean_regret_A=r["mean_regret"],
            cpu_s=r["cpu_s"],
            wall_s=r["sum_job_wall_s"] if "sum_job_wall_s" in r else r["wall_s_sum"],
        )

    path = HERE / "comparison/summary.csv"
    for r in read(path):
        if r["panel"] == "fixed" and r["target"] == "ALL":
            pose(r["arm"], path, r, "fixed_" + r["cohort"])
    for directory in (HERE, BENCH / "search_reconstruction_round"):
        path = directory / "disclosed/comparison/planned.csv"
        for r in read(path):
            if directory == HERE or r["arm"] == "candidate":
                role = r["arm"] if directory == HERE else "differential"
                pose(role, path, r, "disclosed_" + r["cohort"])

    for current, older, cohort in (
        ("fixed", "fixed", "frozen_affinity"),
        ("extension", "extension", "BACE1_disclosed_extension"),
        ("keap/primary", "keap1/primary", "KEAP1_disclosed_SPR_verified_identity"),
        ("keap/seven", "keap1", "KEAP1_disclosed_SPR_database_graph_sensitivity"),
        (
            "keap/exact_csv",
            "keap1/exact_csv",
            "KEAP1_disclosed_SPR_exact_primary_csv_sensitivity",
        ),
    ):
        for directory, part, historical in (
            (HERE / "affinity", current, False),
            (BENCH / "reconstruction_controls_round", older, True),
        ):
            path = directory / part / "assays.csv"
            costs = {
                (r["engine"], r["stage"]): r
                for r in read(directory / part / "costs.csv")
            }
            for r in read(path):
                if historical and r["engine"] != "candidate":
                    continue
                role = "differential" if historical else r["engine"]
                # Cost tables aggregate across all targets and can only be assigned to the
                # single assay/receptor strata whose counts actually equal that aggregate.
                cost = costs[r["engine"], r["stage"]]
                single = (
                    part == "fixed" and r["stage"] == "default"
                ) or current.startswith("keap/")
                append(
                    role,
                    path,
                    task="affinity",
                    cohort=cohort + "_" + r["stage"],
                    target=r["target"],
                    assay=r["assay"],
                    receptor=r["receptor"],
                    planned=r["expected_compounds"],
                    observed=r["observed_compounds"],
                    rho=r["rho"],
                    tau_b=r["tau_b"],
                    correct_3x=r["correct_3x"],
                    pairs_3x=r["pairs_3x"],
                    cpu_s=cost["cpu_s"] if single else "",
                    wall_s=cost["sum_wall_s"] if single else "",
                )

    resource = HERE / "cost"
    path = resource / "cells.csv"
    data = read(path)
    decisions = json.loads((resource / "confirmation.json").read_text())
    for d, seeds in decisions.items():
        for seed, decision in seeds.items():
            completed = [
                r
                for r in data
                if r["query"] + "-" + r["receiver"] == d and r["seed"] == seed
            ]
            for arm in sorted({r["arm"] for r in completed}):
                repeated = [r for r in completed if r["arm"] == arm]
                assert (
                    len(repeated) == 3
                    and len({r["pool_sha256"] for r in repeated}) == 1
                )
                r = repeated[0]
                labels = [
                    "six_CPU_"
                    + ("confirmed" if decision["all_six_cpu"] else "unmatched")
                ]
                if arm in ("candidate", "blind"):
                    labels += [
                        "adaptive_blind_CPU_EG_"
                        + (
                            "confirmed"
                            if decision["adaptive_blind_cpu_eg"]
                            else "unmatched"
                        )
                    ]
                for label in labels:
                    append(
                        arm,
                        path,
                        task="pose",
                        cohort=f"{label}_{d}_{seed}",
                        target="FABP4",
                        planned=1,
                        observed=int(r["status"] == "ok"),
                        mean_top1_A=r["first"],
                        median_top1_A=r["first"],
                        p95_A=r["first"],
                        mean_best5_A=r["best5"],
                        mean_oracle_A=r["best"],
                        mean_regret_A=r["regret"],
                        cpu_s=median(float(v["cpu_s"]) for v in repeated),
                        wall_s=median(float(v["wall_s"]) for v in repeated),
                    )
    return result
