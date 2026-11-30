"""Append a four-version measurement snapshot, or check the archived rows."""

import argparse
import csv
import json
import runpy
from pathlib import Path

HERE = Path(__file__).resolve().parent
POSE = HERE.parent / "geometry_comparison/upstream/four_versions"
LEDGER = HERE / "ledger.csv"
FIELDS = "round_source role engine_source task cohort target assay receptor planned observed mean_top1_A median_top1_A p95_A mean_best5_A mean_oracle_A mean_regret_A rho tau_b correct_3x pairs_3x cpu_s wall_s evidence_file".split()


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def snapshot(build_file, pose_tables, assay_file):
    builds = json.loads(build_file.read_text())["versions"]
    round_source = builds["candidate"]["revision"]
    rows = []

    def add(arm, path, **values):
        row = dict(
            round_source=round_source,
            role=arm,
            engine_source=builds[arm]["revision"],
            evidence_file=str(path.relative_to(HERE.parent.parent)),
            **values,
        )
        rows.append({k: str(row.get(k, "")) for k in FIELDS})

    for path, prefix in pose_tables:
        for r in read(path):
            if r["target"] == "ALL":
                add(
                    r["arm"],
                    path,
                    task="pose",
                    cohort=prefix + r["cohort"],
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
                    wall_s=r["wall_s_sum"],
                )
    if assay_file is None:
        return rows
    path = assay_file
    for r in read(path):
        if r["stage"] == "nominal":
            add(
                r["engine"],
                path,
                task="affinity",
                cohort="nominal",
                target=r["target"],
                assay=r["assay"],
                receptor=r["receptor"],
                planned=r["expected_compounds"],
                observed=r["observed_compounds"],
                rho=r["rho"],
                tau_b=r["tau_b"],
                correct_3x=r["correct_3x"],
                pairs_3x=r["pairs_3x"],
            )
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--append",
        action="store_true",
        help="add a new source snapshot, preserving older rounds",
    )
    args = p.parse_args()
    bench = HERE.parent
    panel = bench / "search_trial_panel/results"
    assays = bench / "search_trial_affinity"
    series = [
        (
            POSE / "builds.json",
            [
                (POSE / "results/summary.csv", ""),
                (HERE / "external/results/summary.csv", ""),
            ],
            HERE / "affinity/results/assays.csv",
        ),
        (
            panel / "builds.json",
            [
                (panel / "summary.csv", ""),
                (assays / "controls/four_versions/summary.csv", ""),
                (bench / "search_trial_nov28/results/summary.csv", "BRD4_transfer_"),
            ],
            assays / "results/assays.csv",
        ),
        (
            bench / "stage_local_structure/fixed/builds.json",
            [
                (bench / "stage_local_structure/fixed/summary.csv", ""),
                (bench / "stage_local_structure/external/summary.csv", "ESR1_transfer_"),
            ],
            bench / "stage_local_affinity/results/assays.csv",
        ),
        (
            bench / "fork_structure/builds.json",
            [
                (bench / "fork_structure/fixed/summary.csv", ""),
                (bench / "fork_structure/external/summary.csv", "MAPK14_transfer_"),
            ],
            bench / "fork_round/affinity/assays.csv",
        ),
    ]
    validation = bench / "rebaseline_validation"
    rebaseline = bench / "rebaseline_search"
    series.append((
        validation / "builds.json",
        [
            (rebaseline / "comparison/summary.csv", ""),
            (rebaseline / "disclosed/pooled/summary.csv", "disclosed_nine_target_"),
            (rebaseline / "seeds/comparison/summary.csv", "eight_new_seeds_"),
        ] + [(validation / ("planned_" + target + ".csv"), target + "_transfer_")
             for target in ("BCL2L1", "DPP4", "NUDT1")],
        validation / "assays.csv",
    ))
    transition = bench / "transition_round"
    series.append((
        transition / "builds.json",
        [
            (transition / "pose_ledger.csv", ""),
            (transition / "disclosed/summary/planned.csv", "disclosed_"),
        ],
        transition / "affinity/assays.csv",
    ))
    block = bench / "block_validation/comparison"
    series.append((block / "builds.json", [(block / "pose_ledger.csv", "")],
                   bench / "round_affinity_nov29/frozen/assays.csv"))
    landscape = bench / "landscape_reconstruction/comparison"
    controls = bench / "reconstruction_controls_round"
    series.append((landscape / "builds.json", [
        (landscape / "fixed.csv", ""),
        (bench / "search_reconstruction_round/disclosed/comparison/planned.csv", "disclosed_"),
        (landscape / "external.csv", "prospective_"),
        (landscape / "matched.csv", ""),
    ], controls / "fixed/assays.csv"))
    old = read(LEDGER) if LEDGER.exists() else []
    additions = []
    snapshots = []
    for build_file, pose_tables, assay_file in series:
        fresh = snapshot(build_file, pose_tables, assay_file)
        if build_file == bench / "fork_structure/builds.json":
            disclosed = bench / "fork_structure/disclosed"
            fresh.extend(snapshot(build_file, [
                (disclosed / "ESR1/summary.csv", "disclosed_ESR1_"),
                (disclosed / "BRD4/summary.csv", "disclosed_BRD4_"),
                (bench / "gate_round/holdout/results/summary.csv", "HSP90AA1_transfer_"),
            ], None))
        if build_file == validation / "builds.json":
            fresh.extend(snapshot(build_file, [(validation / "matched_cost.csv", "")], None))
        if build_file == block / "builds.json":
            extra = snapshot(build_file, [], bench / "round_affinity_nov29/extension/assays.csv")
            fresh.extend(dict(r, cohort="BACE1_within_series_extension") for r in extra)
        if build_file == landscape / "builds.json":
            for folder, cohort in (
                ("extension", "BACE1_disclosed_extension"),
                ("keap1/primary", "KEAP1_prospective_SPR_verified_identity"),
                ("keap1", "KEAP1_SPR_database_graph_sensitivity"),
                ("keap1/exact_csv", "KEAP1_SPR_exact_primary_csv_sensitivity"),
            ):
                fresh.extend(dict(r, cohort=cohort) for r in snapshot(build_file, [], controls / folder / "assays.csv"))
        snapshots.append(fresh)
    allocation = runpy.run_path(str(bench / "allocation_transfer/ledger_rows.py"))
    snapshots.append(allocation["rows"](FIELDS))
    scout = runpy.run_path(str(bench / "scout_validation/ledger_rows.py"))
    snapshots.append(scout["rows"](FIELDS))
    diverse = runpy.run_path(str(bench / "diverse100/ledger_rows.py"))
    snapshots.append(diverse["rows"](FIELDS))
    continuation = runpy.run_path(str(bench / "diverse100/native_extension/ledger_rows.py"))
    snapshots.append(continuation["rows"](FIELDS))
    rebuild = runpy.run_path(str(bench / "research_rebuild/ledger_rows.py"))
    snapshots.append(rebuild["rows"](FIELDS))
    experimental = runpy.run_path(str(bench / "experimental_affinity/ledger_rows.py"))
    snapshots.append(experimental["rows"](FIELDS))
    for fresh in snapshots:
        revision = fresh[0]["round_source"]
        existing = [r for r in old if r["round_source"] == revision]
        if existing == fresh:
            print(f"Verified {len(fresh)} records for {revision}")
        elif args.append and existing and existing == fresh[:len(existing)]:
            additions.extend(fresh[len(existing):])
        elif existing:
            raise ValueError(f"Different measurements for existing round {revision}")
        elif not args.append:
            raise ValueError(
                f"Round {revision} missing; use --append after verifying evidence"
            )
        else:
            additions.extend(fresh)
    if additions:
        with LEDGER.open("w", newline="") as f:
            w = csv.DictWriter(f, FIELDS, lineterminator="\n")
            w.writeheader()
            w.writerows(old + additions)
        print(f"Added {len(additions)} records")


if __name__ == "__main__":
    main()
