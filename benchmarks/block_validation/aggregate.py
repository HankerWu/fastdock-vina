"""Generate or independently verify all permanent-role structural ledger inputs."""

import argparse
import json
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
SEARCH = BENCH / "round_search_nov29"
PREVIOUS = BENCH / "transition_round"
sys.path.insert(0, str(PREVIOUS))
import scaffolds

sys.path.insert(0, str(BENCH / "geometry_comparison/upstream/four_versions"))
import evaluate
from run_panel import csvfile

ROLES = ("official", "parent", "stable", "candidate")
METRICS = ("mean_first", "median", "p95", "mean_best5", "mean_best", "mean_regret")
PROTO = ("cognate", "reciprocal")


def render(out):
    out.mkdir(exist_ok=True)
    versions = {
        r: v
        for r, v in json.loads((PREVIOUS / "builds.json").read_text())[
            "versions"
        ].items()
        if r in ROLES
    }
    new = json.loads((SEARCH / "candidate-build.json").read_text())
    versions["candidate"] = dict(
        revision="786349796ac46351896f1022d9b8076d971009f6",
        original_commit=new["revision"],
        src_tree=new["src_tree"],
        binary_sha256=new["binary_sha256"],
        receipt="benchmarks/round_search_nov29/candidate-build.json",
    )
    for fam in ("KIF11", "PDE6D"):
        assert json.loads((HERE / fam / "binaries.json").read_text()) == {
            r: v["binary_sha256"] for r, v in versions.items()
        }
    assert (SEARCH / "fixed/binary.sha256").read_text().strip() == versions[
        "candidate"
    ]["binary_sha256"]
    (out / "builds.json").write_text(
        json.dumps(dict(versions=versions), indent=2) + "\n"
    )
    smiles = scaffolds.render(
        HERE / "inputs.tar.xz",
        [BENCH / "transition_validation/external/inputs.tar.xz"],
        expected_ids=("1Q0B", "5ML3"),
    )
    csvfile(out / "scaffolds.csv", smiles)

    # Preserve original native cells; there are 36 reciprocal cells at nine targets.
    ref = evaluate.read(PREVIOUS / "disclosed/summary/cells.csv")
    cells = [r for r in ref if r["arm"] in ROLES[:3]]
    fixed = evaluate.read(SEARCH / "fixed/cells.csv")
    inputs = [r for r in fixed if r["cohort"] == "reciprocal"]
    for family in ("ESR1", "BRD4", "MAPK14", "HSP90AA1"):
        inputs += [
            r
            for r in evaluate.read(HERE / "disclosed" / family / "cells.csv")
            if r["cohort"] == "reciprocal"
        ]
    assert len(inputs) == 36
    cells.extend(dict(r, cohort="nine_target_reciprocal") for r in inputs)
    for family in ("BCL2L1", "DPP4", "NUDT1", "ADRB2", "XIAP", "KIF11", "PDE6D"):
        if family in ("KIF11", "PDE6D"):
            data = evaluate.read(HERE / family / "cells.csv")
        else:
            data = evaluate.read(HERE / "disclosed" / family / "cells.csv")
            if family in ("ADRB2", "XIAP"):
                data += [
                    r
                    for r in evaluate.read(
                        BENCH / "transition_validation/external" / family / "cells.csv"
                    )
                    if r["arm"] in ROLES[:3]
                ]
        cells.extend(dict(r, cohort=family + "_" + r["cohort"]) for r in data)
    csvfile(out / "cells.csv", cells)
    evaluate.summaries(out)
    summary = [r for r in evaluate.read(out / "summary.csv") if r["target"] == "ALL"]
    by = {(r["cohort"], r["arm"]): r for r in summary}
    # Set the original denominator even when no reciprocal inputs could be prepared.
    for family, n in (
        ("KIF11", 8),
        ("PDE6D", 8),
        ("BCL2L1", 16),
        ("NUDT1", 16),
        ("DPP4", 16),
    ):
        for protocol in PROTO:
            label = family + "_" + protocol
            for arm in ROLES:
                row = by.get((label, arm))
                if row is None:
                    row = dict.fromkeys(summary[0], "")
                    row.update(
                        cohort=label,
                        target="ALL",
                        arm=arm,
                        valid=0,
                        empty=0,
                        failed=0,
                        scheduled=0,
                    )
                    summary.append(row)
                row["unprepared"] = n - int(row["scheduled"])
                row["scheduled"] = n

    for r in evaluate.read(SEARCH / "comparison/summary.csv"):
        if r["arm"] in ROLES and r["target"] == "ALL":
            row = dict(
                r, cohort=r["panel"] + "_" + r["cohort"], wall_s_sum=r["sum_job_wall_s"]
            )
            summary.append(row)
    confirmed = json.loads((HERE / "cost/confirmation.json").read_text())
    ok = {
        (d, s)
        for d, data in confirmed.items()
        for s, v in data.items()
        if v["accepted"]
    }
    raw = evaluate.read(HERE / "cost/cells.csv")
    for arm in ROLES:
        runs = [
            r
            for r in raw
            if (r["query"] + "-" + r["receiver"], r["seed"]) in ok and r["arm"] == arm
        ]
        representatives = [r for r in runs if r["cohort"].startswith("budget0-")]
        assert len(representatives) == len(ok) and len(runs) == 3 * len(ok)
        # Three timing repeats share the same published pool.
        rs = dict.fromkeys(METRICS, "")
        if representatives:
            import numpy as np

            x = np.array([float(r["first"]) for r in representatives])
            q = evaluate.quantiles(x, np.full(len(x), 1 / len(x)), (0.5, 0.95))
            rs.update(median=q[0], p95=q[1])
            for k in ("first", "best5", "best", "regret"):
                rs["mean_" + k] = np.mean([float(r[k]) for r in representatives])
        summary.append(
            dict(
                cohort="independent_cpu",
                target="ALL",
                arm=arm,
                scheduled=4,
                valid=len(ok),
                cpu_s=sum(float(r["cpu_s"]) for r in runs),
                wall_s_sum=sum(float(r["wall_s"]) for r in runs),
                **rs,
            )
        )
    # Comparing target means preserves family weighting. Percentiles and severe
    # counts below describe the pooled observed cells in the registered protocol.
    import numpy as np

    gates = {}
    for protocol in PROTO:
        gates[protocol] = {}
        for arm in ROLES:
            by_target = [
                [
                    float(r["first"])
                    for r in cells
                    if r["arm"] == arm
                    and r["cohort"] == f"{family}_{protocol}"
                    and r["status"] == "ok"
                ]
                for family in ("KIF11", "PDE6D")
            ]
            vals = np.array([v for group in by_target for v in group])
            gates[protocol][arm] = dict(
                planned=16,
                observed=len(vals),
                families_observed=sum(bool(x) for x in by_target),
                target_equal_mean=float(np.mean([np.mean(x) for x in by_target if x]))
                if len(vals)
                else None,
                pooled_gt5=int((vals > 5).sum()),
                pooled_gt10=int((vals > 10).sum()),
                pooled_p95=float(
                    evaluate.quantiles(
                        vals, np.full(len(vals), 1 / len(vals)), (0.95,)
                    )[0]
                )
                if len(vals)
                else None,
            )
    eight = {
        r["arm"]: float(r["mean_first"])
        for r in summary
        if r["cohort"] == "eight_streams_reciprocal"
    }
    assays = evaluate.read(BENCH / "round_affinity_nov29/frozen/assays.csv")
    correct = sum(
        float(r["correct_3x"])
        for r in assays
        if r["stage"] == "nominal" and r["engine"] == "candidate"
    )
    checks = dict(
        complete_reciprocal_family=any(
            len(
                [
                    r
                    for r in cells
                    if r["cohort"] == fam + "_reciprocal"
                    and r["arm"] == "candidate"
                    and r["status"] == "ok"
                ]
            )
            == 8
            for fam in ("KIF11", "PDE6D")
        ),
        both_protocols_beat_all_baselines=all(
            gates[p]["candidate"]["target_equal_mean"] is not None
            and all(
                gates[p]["candidate"]["target_equal_mean"]
                < gates[p][a]["target_equal_mean"]
                for a in ROLES[:3]
            )
            for p in PROTO
        ),
        both_protocols_control_tails=all(
            gates[p]["candidate"]["observed"] > 0
            and all(
                gates[p]["candidate"]["pooled_gt5"] <= gates[p][a]["pooled_gt5"]
                and gates[p]["candidate"]["pooled_p95"] <= gates[p][a]["pooled_p95"]
                for a in ROLES[:3]
            )
            for p in PROTO
        ),
        eight_seed_mean_vs_upstream=all(
            eight["candidate"] <= eight[a] for a in ("official", "parent")
        ),
        at_least_90_fixed_affinity=correct >= 90,
    )
    timing_cost = dict(
        processes=len(raw),
        cpu_s=sum(float(r["cpu_s"]) for r in raw),
        summed_job_wall_s=sum(float(r["wall_s"]) for r in raw),
        peak_rss_kib=max(int(r["peak_rss_kib"]) for r in raw),
    )
    decision = dict(
        prospective=gates,
        checks=checks,
        promote=all(checks.values()),
        timing_program_including_calibration_and_rejected_confirmations=timing_cost,
    )
    (out / "decision.json").write_text(json.dumps(decision, indent=2) + "\n")
    fields = [
        "cohort",
        "target",
        "arm",
        "scheduled",
        "valid",
        "unprepared",
        *METRICS,
        "cpu_s",
        "wall_s_sum",
    ]
    csvfile(
        out / "pose_ledger.csv", [{k: r.get(k, "") for k in fields} for r in summary]
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    if a.write:
        render(HERE / "comparison")
    else:
        with tempfile.TemporaryDirectory() as tmp:
            dest = Path(tmp)
            render(dest)
            for file in dest.iterdir():
                assert (
                    file.read_bytes() == (HERE / "comparison" / file.name).read_bytes()
                ), file.name
        print(
            "Verified source identities, scaffold comparison, disclosed/independent cells, and ledger inputs."
        )
