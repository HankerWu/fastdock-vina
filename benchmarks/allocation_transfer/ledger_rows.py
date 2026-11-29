"""Assemble prospective, seed-panel and fixed-ensemble rows with their actual denominators."""

import csv
import json
import runpy
from pathlib import Path

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def rows(fields):
    previous = runpy.run_path(str(BENCH / "round_evaluation/ledger_rows.py"))
    result = previous["rows"](fields)
    versions = json.loads(
        (BENCH / "landscape_reconstruction/comparison/builds.json").read_text()
    )["versions"]
    sources = {role: v["revision"] for role, v in versions.items()}
    sources.update(
        de=sources["candidate"],
        blind=previous["BLIND"],
        candidate=previous["CANDIDATE"],
        redraw="c18b1d44e43d080193d2c5e9e5a0481246a2a0dd",
    )

    def add(role, path, **k):
        row = dict(
            round_source=sources["candidate"],
            role="differential" if role == "de" else role,
            engine_source=sources[role],
            evidence_file=str(path.relative_to(BENCH.parent)),
            **k,
        )
        result.append({f: str(row.get(f, "")) for f in fields})

    def pose(path, r, role, cohort, planned, target="ALL"):
        add(
            role,
            path,
            task="pose",
            cohort=cohort,
            target=target,
            planned=planned,
            observed=r.get("valid", 0),
            **{
                a: r.get(b, "")
                for a, b in (
                    ("mean_top1_A", "mean_first"),
                    ("median_top1_A", "median"),
                    ("p95_A", "p95"),
                    ("mean_best5_A", "mean_best5"),
                    ("mean_oracle_A", "mean_best"),
                    ("mean_regret_A", "mean_regret"),
                    ("cpu_s", "cpu_s"),
                )
            },
            wall_s=r.get("wall_s_sum", r.get("sum_job_wall_s", "")),
        )

    path = BENCH / "exploration_allocation/comparison/summary.csv"
    supplemental = {}
    for r in read(path):
        if r["target"] != "ALL":
            continue
        panel, group, arm = r["panel"], r["cohort"], r["arm"]
        role = "de" if arm == "original_de" else arm
        if panel == "eight_streams" or (panel == "fixed" and role == "blind"):
            pose(path, r, role, panel + "_" + group, r["scheduled"])
        elif panel in ("KEAP1", "USP7"):
            supplemental[panel, group, role] = r
    for panel in ("KEAP1", "USP7"):
        for role in ("official", "parent", "stable", "de", "blind", "candidate"):
            for group, planned in (("cognate", 12), ("reciprocal", 24)):
                pose(
                    path,
                    supplemental.get((panel, group, role), {}),
                    role,
                    "disclosed_" + panel + "_" + group,
                    planned,
                    panel,
                )
    for panel in ("SIGMAR1", "SIGMAR1_topology", "WDR5"):
        path = HERE / panel / "planned.csv"
        for r in read(path):
            pose(
                path,
                r,
                r["arm"],
                panel + "_" + r["cohort"],
                r["scheduled"],
                panel.split("_")[0],
            )
    path = HERE / "assay/assays.csv"
    for r in read(path):
        add(
            r["arm"],
            path,
            task="affinity",
            cohort="WDR5_" + r["view"] + "_exact",
            target="WDR5",
            assay=r["assay"],
            receptor="6E1Y",
            planned=r["measured"],
            observed=r["exact_n"],
            rho=r["rho"],
            tau_b=r["tau_b"],
            correct_3x=r["exact_correct"],
            pairs_3x=r["exact_pairs"],
        )
        if int(r["bound_pairs"]):
            add(
                r["arm"],
                path,
                task="affinity",
                cohort="WDR5_" + r["view"] + "_bound_pairs",
                target="WDR5",
                assay=r["assay"],
                receptor="6E1Y",
                correct_3x=r["bound_correct"],
                pairs_3x=r["bound_pairs"],
            )
    path = BENCH / "local_response_round/results/summary.csv"
    for r in read(path):
        add(
            "official",
            path,
            task="fixed_pool_response",
            cohort=r["stage"],
            target="ALL",
            planned=10,
            observed=r["n"],
            mean_top1_A=r["mean"],
            median_top1_A=r["median"],
            p95_A=r["p95"],
            mean_best5_A=r["best5"],
            mean_oracle_A=r["oracle"],
            mean_regret_A=r["regret"],
        )
    return result
