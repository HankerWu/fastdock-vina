"""Append comparable historical panels with their original preparation denominators."""
import csv
import json
import runpy
from pathlib import Path

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
SCOUT = "ceb7f9107c9851093098f4f4cd7285e9d3f78eed"


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def rows(fields):
    builds = json.loads((BENCH / "landscape_reconstruction/comparison/builds.json").read_text())["versions"]
    ids = {k: v["revision"] for k, v in builds.items()}
    ids.update(de=ids["candidate"], candidate=SCOUT, detached="cc85dafd6392ed11a6e17c0adfb85183b80aa8bb",
               blind="844e23c5cf4cf22dd05939b7156dc4f4f80b6255", renewal="e54ab53d95ff16f0576901d79d30cc6dc75b8219",
               redraw="c18b1d44e43d080193d2c5e9e5a0481246a2a0dd")
    records = []

    def add(role, path, **values):
        record = dict(round_source=SCOUT, role=role, engine_source=ids[role],
                      evidence_file=str(path.relative_to(BENCH.parent)), **values)
        records.append({f: str(record.get(f, "")) for f in fields})

    comparison = BENCH / "persistent_scout/comparison"
    denominators = {(r["panel"], r["cohort"]): r["planned"] for r in read(comparison / "original_denominators.csv")}
    path = comparison / "summary.csv"
    summary = [r for r in read(path) if r["target"] == "ALL" and r["panel"] != "regression"]
    def pose(path, r, name, planned):
        add(r["arm"], path, task="pose", cohort=name, target="ALL", planned=planned, observed=r["valid"],
            mean_top1_A=r["mean_first"], median_top1_A=r["median"], p95_A=r["p95"], mean_best5_A=r["mean_best5"],
            mean_oracle_A=r["mean_best"], mean_regret_A=r["mean_regret"], cpu_s=r["cpu_s"],
            wall_s=r.get("sum_job_wall_s", r.get("wall_s_sum", "")))
    for r in summary:
        k = r["panel"], r["cohort"]
        pose(path, r, "_".join(k), denominators.get(k, r["scheduled"]))
    for panel, cohort in denominators:
        if any(r["panel"] == panel and r["cohort"] == cohort for r in summary):
            continue
        roles = {r["arm"] for r in summary if r["panel"] == panel}
        for role in sorted(roles):
            add(role, comparison / "original_denominators.csv", task="pose", cohort=f"{panel}_{cohort}", target=panel,
                planned=denominators[panel, cohort], observed=0)
    path = comparison / "disclosed/planned.csv"
    for r in read(path):
        pose(path, r, "regression_" + r["cohort"], r["scheduled"])

    for part in ("fixed", "extension", "keap/primary", "keap/seven", "keap/exact_csv"):
        path = HERE / "affinity" / part / "assays.csv"
        for r in read(path):
            add(r["engine"], path, task="affinity", cohort=part + "_" + r["stage"], target=r["target"],
                assay=r["assay"], receptor=r["receptor"], planned=r["expected_compounds"], observed=r["observed_compounds"],
                rho=r["rho"], tau_b=r["tau_b"], correct_3x=r["correct_3x"], pairs_3x=r["pairs_3x"])
    path = HERE / "affinity/wdr/assays.csv"
    for r in read(path):
        add("candidate", path, task="affinity", cohort="WDR5_" + r["view"] + "_exact", target="WDR5",
            assay=r["assay"], receptor="6E1Y", planned=r["measured"], observed=r["exact_n"], rho=r["rho"],
            tau_b=r["tau_b"], correct_3x=r["exact_correct"], pairs_3x=r["exact_pairs"])
    records.extend(runpy.run_path(str(BENCH / "scout_transfer/ledger_rows.py"))["rows"](fields))
    results = BENCH / "retinol_response/results"
    system_hashes = json.loads((results.parent / "manifest.json").read_text())
    for setname in ("primary", "recovery"):
        path = results / setname / "cells.csv"
        for r in read(path):
            if r["support"] != "all_finite":
                continue
            dry = r["arm"] in ("dry_static", "ligand", "joint")
            model = "dry" if dry else "wet"
            role = "CHARMM36_" + model
            ids[role] = "OpenMM8.6.1/" + system_hashes[f"prepared/{model}.xml.gz"]
            add(role, path, task="fixed_pool_response", cohort="RBP4_47poses_" + setname + "_" + r["arm"],
                target="RBP4", receptor="3FMZ", planned=r["registered"], observed=r["n"],
                mean_top1_A=r["top1_A"], mean_best5_A=r["best5_A"], mean_oracle_A=r["oracle_A"],
                mean_regret_A=r["regret_A"])
    return records
