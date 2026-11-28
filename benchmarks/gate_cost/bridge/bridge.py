"""Discover local reachable CPU on one seed and test it on two distinct seeds."""

import argparse
import json
import math
import os
import resource
import statistics
import sys
import tarfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import timing
from timing import DIRECTIONS, fixture_specs, panel, snapshot, write_json

ROLES = {
    "official": "official",
    "parent": "parent",
    "predecessor": "stable",
    "production": "candidate",
}
CAPS = (3000, 120000)
SEEDS = {
    "discovery": 74319,
    "validation": 74323,
    "interpolation": 74323,
    "confirmation": 93529,
}


def direction(row):
    return row["query"] + "-" + row["receiver"]


def endpoints(rows, stage, limits=None):
    result = {}
    for d in DIRECTIONS:
        if limits is not None and limits[d]["exclusions"]:
            result[d] = {"skipped": True}
            continue
        data = [
            r for r in rows if direction(r) == d and r["cohort"].startswith(stage + "_")
        ]
        reasons, measured = [], {}
        for role in ROLES:
            measured[role] = {}
            for cap in CAPS:
                group = [r for r in data if r["arm"] == role and int(r["cap"]) == cap]
                assert len(group) == 2 and len({r["cohort"] for r in group}) == 2
                times = [float(r["cpu_s"]) for r in group]
                valid = all(r["status"] == "ok" and r["pool_sha256"] for r in group)
                exact = valid and group[0]["pool_sha256"] == group[1]["pool_sha256"]
                ratio = max(times) / min(times)
                if not exact:
                    reasons.append(f"{role}/{cap}:failed or non-identical")
                if limits is not None and ratio > 1.25:
                    reasons.append(f"{role}/{cap}:repetition")
                measured[role][str(cap)] = {
                    "cpu_s": times,
                    "ratio": ratio,
                    "identical": exact,
                }
        lo = max(max(x[str(CAPS[0])]["cpu_s"]) for x in measured.values())
        hi = min(min(x[str(CAPS[1])]["cpu_s"]) for x in measured.values())
        decision = {
            "measurements": measured,
            "intersection": [lo, hi],
            "exclusions": reasons,
        }
        if not lo < hi:
            reasons.append("empty-intersection")
        if limits is None:
            if not reasons:
                decision["target_cpu_s"] = math.sqrt(lo * hi)
        else:
            target = limits[d]["target_cpu_s"]
            if not lo <= target <= hi:
                reasons.append("frozen-target-outside-repeated-endpoints")
            decision["target_cpu_s"] = target
            if not reasons:
                caps = {}
                for role, x in measured.items():
                    a, b = [statistics.median(x[str(k)]["cpu_s"]) for k in CAPS]
                    caps[role] = round(
                        CAPS[0] + (target - a) * (CAPS[1] - CAPS[0]) / (b - a)
                    )
                decision["caps"] = caps
        result[d] = decision
    return result


def actual(rows, stage, calibration, previous=None):
    result = {}
    for d in DIRECTIONS:
        entry = calibration[d]
        if "caps" not in entry or (previous and previous[d].get("exclusions")):
            result[d] = {"skipped": True}
            continue
        select = {
            r["arm"]: r for r in rows if direction(r) == d and r["cohort"] == stage
        }
        assert set(select) == set(ROLES)
        target = entry["target_cpu_s"]
        ratios = {role: float(r["cpu_s"]) / target for role, r in select.items()}
        paired = {
            role: ratios["production"] / ratios[role]
            for role in ROLES
            if role != "production"
        }
        excluded = [
            role
            for role, v in ratios.items()
            if not 0.8 <= v <= 1.25 or select[role]["status"] != "ok"
        ]
        excluded.extend(
            "production/" + role for role, v in paired.items() if not 0.8 <= v <= 1.25
        )
        result[d] = {
            "target_cpu_s": target,
            "target_ratios": ratios,
            "production_paired_ratios": paired,
            "exclusions": excluded,
        }
    return result


def run(builds, work, out):
    work.mkdir(parents=True, exist_ok=False)
    out.mkdir(parents=True, exist_ok=False)
    raw = work / "raw"
    raw.mkdir()
    os.sched_setaffinity(0, {timing.CORE})
    cpu, wall = time.process_time(), time.monotonic()
    specs = fixture_specs(work / "fixtures")
    prep = {
        "activity": "restore prepared inputs and evaluator references",
        "cpu_s": time.process_time() - cpu,
        "wall_s": time.monotonic() - wall,
        "peak_python_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    }
    historical = json.loads(
        (HERE.parents[1] / "fork_structure/builds.json").read_text()
    )["versions"]
    bins = {
        role: builds / ("stable" if role == "production" else role) / "vina"
        for role in ROLES
    }
    checks = {}
    for role, binary in bins.items():
        identity = historical[ROLES[role]]
        checks[role] = {
            "revision": identity["revision"],
            "src_tree": identity["src_tree"],
            "sha256": panel.engine.digest(binary),
        }
        assert checks[role]["sha256"] == identity["binary_sha256"]
    write_json(
        out / "context.json",
        {"binaries": checks, "preparation": prep, "seeds": SEEDS, "cpu": timing.CORE},
    )
    rows, ranks, loads = [], [], []

    def one(cohort, d, role, cap, seed):
        s = specs[d]
        for p in (
            s[0] / s[1]["pdb"] / "ligand.pdbqt",
            s[0] / s[2]["pdb"] / "receptor.pdbqt",
        ):
            p.read_bytes()
        before = snapshot()
        row, poses = panel.run_cell(
            (ROLES[role], bins[role], raw, (cohort, *s, seed, cap))
        )
        row["arm"] = role
        rows.append(row)
        ranks.extend(poses)
        loads.append({"key": row["key"], "before": before, "after": snapshot()})

    prev = None
    for stage in ("discovery", "validation"):
        tasks = [
            (d, role, cap)
            for cap in CAPS
            for d in DIRECTIONS
            if not prev or not prev[d]["exclusions"]
            for role in ROLES
        ]
        for rep, order in enumerate((tasks, reversed(tasks)), 1):
            for d, role, cap in order:
                one(f"{stage}_{rep}_{cap}", d, role, cap, SEEDS[stage])
        decisions = endpoints(rows, stage, prev)
        write_json(out / (stage + ".json"), decisions)
        prev = decisions
    calibration = prev
    prev = None
    for stage in ("interpolation", "confirmation"):
        for d in DIRECTIONS:
            if "caps" not in calibration[d] or (prev and prev[d]["exclusions"]):
                continue
            for role, cap in calibration[d]["caps"].items():
                one(stage, d, role, cap, SEEDS[stage])
        prev = actual(rows, stage, calibration, prev)
        write_json(out / (stage + ".json"), prev)
    panel.engine.csvfile(out / "cells.csv", rows)
    panel.engine.csvfile(out / "ranks.csv", ranks)
    write_json(out / "load.json", loads)
    with tarfile.open(out / "raw.tar.xz", "w:xz") as tar:
        for p in sorted(raw.iterdir()):
            tar.add(p, arcname=p.name)
    write_json(out / "independent_coordinates.json", panel.verify(out, len(rows)))


def verify(out):
    rows = panel.read(out / "cells.csv")
    discovery = endpoints(rows, "discovery")
    assert discovery == json.loads((out / "discovery.json").read_text())
    calibration = endpoints(rows, "validation", discovery)
    assert calibration == json.loads((out / "validation.json").read_text())
    interp = actual(rows, "interpolation", calibration)
    confirm = actual(rows, "confirmation", calibration, interp)
    for stage, result in (("interpolation", interp), ("confirmation", confirm)):
        assert result == json.loads((out / (stage + ".json")).read_text())
    for r in rows:
        assert int(r["seed"]) == SEEDS[r["cohort"].split("_")[0]]
        if r["cohort"] in ("interpolation", "confirmation"):
            assert int(r["cap"]) == calibration[direction(r)]["caps"][r["arm"]]
    context = json.loads((out / "context.json").read_text())
    history = json.loads((HERE.parents[1] / "fork_structure/builds.json").read_text())[
        "versions"
    ]
    for role, identity in context["binaries"].items():
        old = history[ROLES[role]]
        assert (identity["sha256"], identity["revision"], identity["src_tree"]) == (
            old["binary_sha256"],
            old["revision"],
            old["src_tree"],
        )
    with tarfile.open(out / "raw.tar.xz") as archive:
        for r in rows:
            cmd = json.load(archive.extractfile(r["key"] + ".argv.json"))
            assert Path(cmd[0]).parent.name == (
                "stable" if r["arm"] == "production" else r["arm"]
            )
            assert int(cmd[cmd.index("--max_evals") + 1]) == int(r["cap"])
            assert int(cmd[cmd.index("--seed") + 1]) == int(r["seed"])
            for flag, value in [
                ("--cpu", "1"),
                ("--exhaustiveness", "3"),
                ("--num_modes", "9"),
                ("--energy_range", "100"),
                ("--spacing", "0.375"),
            ]:
                assert cmd[cmd.index(flag) + 1] == value
            assert Path(cmd[cmd.index("--ligand") + 1]).parent.name == r["query"]
            assert Path(cmd[cmd.index("--receptor") + 1]).parent.name == r["receiver"]
    assert len({r["key"] for r in rows}) == len(rows)
    audit = panel.verify(out, len(rows))
    print(
        json.dumps(
            {
                "geometry": audit,
                "discovered": sum(not d["exclusions"] for d in discovery.values()),
                "caps_frozen": sum("caps" in d for d in calibration.values()),
                "interpolated_matches": sum(
                    d.get("exclusions") == [] for d in interp.values()
                ),
                "independent_matches": sum(
                    d.get("exclusions") == [] for d in confirm.values()
                ),
            }
        )
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    s = p.add_subparsers(dest="mode", required=True)
    cfg = s.add_parser("run")
    for name in ("builds", "work", "out"):
        cfg.add_argument(name, type=lambda s: Path(s).resolve())
    s.add_parser("verify").add_argument("out", type=Path)
    a = vars(p.parse_args())
    cmd = a.pop("mode")
    run(**a) if cmd == "run" else verify(**a)
