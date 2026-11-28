"""Run and independently verify the preregistered FKBP1A cost experiment."""

import argparse
import json
import os
import resource
import statistics
import sys
import tarfile
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "search_trial_panel"))
import panel

CAPS = (3000, 12000, 120000)
DIRECTIONS = ("1FKG-1FKH", "1FKH-1FKG")
TARGETS = {"1FKG-1FKH": 2.478997593534532, "1FKH-1FKG": 2.939195755337249}
CORE = 8


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2) + "\n")


def evaluate(rows, roles):
    decisions, repeats = {}, []
    for direction in DIRECTIONS:
        target = TARGETS[direction]
        included = [r for r in rows if f"{r['query']}-{r['receiver']}" == direction]
        reasons, proposed = [], {}
        for role in roles:
            medians = []
            for cap in CAPS:
                group = [
                    r
                    for r in included
                    if r["arm"] == role
                    and r["cohort"].startswith("pilot")
                    and int(r["cap"]) == cap
                ]
                assert len(group) == 2 and len({r["cohort"] for r in group}) == 2
                times = [float(r["cpu_s"]) for r in group]
                ratio = max(times) / min(times)
                same = (
                    bool(group[0]["pool_sha256"])
                    and group[0]["pool_sha256"] == group[1]["pool_sha256"]
                )
                good = (
                    all(r["status"] == "ok" for r in group) and same and ratio <= 1.25
                )
                repeats.append(
                    {
                        "direction": direction,
                        "arm": role,
                        "cap": cap,
                        "cpu1": times[0],
                        "cpu2": times[1],
                        "ratio": ratio,
                        "identical": same,
                        "eligible": good,
                    }
                )
                if not good:
                    reasons.append(f"{role}/{cap}:repeat")
                medians.append(statistics.median(times))
            if not medians[0] < medians[1] < medians[2]:
                reasons.append(role + ":nonmonotone")
            elif not medians[0] <= target <= medians[2]:
                reasons.append(role + ":unbracketed")
            else:
                i = 0 if target <= medians[1] else 1
                proposed[role] = round(
                    CAPS[i]
                    + (CAPS[i + 1] - CAPS[i])
                    * (target - medians[i])
                    / (medians[i + 1] - medians[i])
                )
        decision = {"target_cpu_s": target, "probe_exclusions": reasons}
        if not reasons:
            decision["caps"] = proposed
            for stage in ("validation", "confirmation"):
                stage_rows = {r["arm"]: r for r in included if r["cohort"] == stage}
                if not stage_rows:
                    break
                assert set(stage_rows) == set(roles)
                ratios = {
                    role: float(r["cpu_s"]) / target for role, r in stage_rows.items()
                }
                rejected = [
                    role
                    for role, ratio in ratios.items()
                    if not 0.8 <= ratio <= 1.25 or stage_rows[role]["status"] != "ok"
                ]
                pairs = {}
                if "candidate" in roles:
                    pairs = {
                        role: ratios["candidate"] / ratios[role]
                        for role in roles
                        if role != "candidate"
                    }
                    rejected += [
                        "candidate/" + role
                        for role, ratio in pairs.items()
                        if not 0.8 <= ratio <= 1.25
                    ]
                decision[stage] = {
                    "target_ratios": ratios,
                    "candidate_paired_ratios": pairs,
                    "exclusions": rejected,
                }
                if rejected:
                    break
        decisions[direction] = decision
    return decisions, repeats


def snapshot():
    return {
        "loadavg": list(os.getloadavg()),
        "affinity": sorted(os.sched_getaffinity(0)),
        "cpu8_ticks": next(
            x
            for x in Path("/proc/stat").read_text().splitlines()
            if x.startswith("cpu8 ")
        ),
    }


def fixture_specs(fixtures):
    result = {}
    for cohort, path, query, rx, ref, seed, _ in panel.engine.panel(fixtures):
        direction = query["pdb"] + "-" + rx["pdb"]
        if cohort == "reciprocal" and seed == 85231 and direction in DIRECTIONS:
            result[direction] = (path, query, rx, ref)
    assert set(result) == set(DIRECTIONS)
    return result


def run(builds, work, record, candidate):
    os.sched_setaffinity(0, {CORE})
    work.mkdir(parents=True, exist_ok=False)
    record.mkdir(parents=True, exist_ok=True)
    raw = work / "raw"
    raw.mkdir()
    roles = ["official", "parent", "stable"] + (["candidate"] if candidate else [])
    binaries = {role: builds / role / "vina" for role in roles}
    if candidate:
        binaries["candidate"] = candidate
    for role in roles[:3]:
        identity = json.loads((HERE / "builds" / (role + ".json")).read_text())
        assert (
            panel.engine.digest(binaries[role]) == identity["binary_sha256"]
            and identity["historical_hash_matches"]
        )
    cpu0, wall0 = time.process_time(), time.monotonic()
    specs = fixture_specs(work / "fixtures")
    prep = {
        "activity": "extract and verify immutable common prepared inputs and construct evaluator references",
        "cpu_s": time.process_time() - cpu0,
        "wall_s": time.monotonic() - wall0,
        "peak_python_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    }
    rows, ranks, load = [], [], []
    batches = [(d, role, cap) for cap in CAPS for d in DIRECTIONS for role in roles]

    def one(cohort, direction, role, cap, seed):
        spec = specs[direction]
        for f in (
            spec[0] / spec[1]["pdb"] / "ligand.pdbqt",
            spec[0] / spec[2]["pdb"] / "receptor.pdbqt",
        ):
            f.read_bytes()
        before = snapshot()
        row, poses = panel.run_cell(
            (role, binaries[role], raw, (cohort, *spec, seed, cap))
        )
        load.append({"key": row["key"], "before": before, "after": snapshot()})
        rows.append(row)
        ranks.extend(poses)
        return row

    for idx, jobs in enumerate((batches, reversed(batches)), 1):
        for d, role, cap in jobs:
            one(f"pilot{idx}_{cap}", d, role, cap, 74317)
    for stage, seed in (("validation", 74317), ("confirmation", 93529)):
        decisions, _ = evaluate(rows, roles)
        for d, decision in decisions.items():
            if "caps" not in decision:
                continue
            if stage == "confirmation" and decision["validation"]["exclusions"]:
                continue
            for role in roles:
                one(stage, d, role, decision["caps"][role], seed)
    decisions, repeats = evaluate(rows, roles)
    for name, tbl in (("cells", rows), ("ranks", ranks), ("repeats", repeats)):
        panel.engine.csvfile(record / (name + ".csv"), tbl)
    write_json(record / "load.json", load)
    write_json(record / "decisions.json", decisions)
    write_json(
        record / "context.json",
        {
            "roles": roles,
            "prep": prep,
            "core": CORE,
            "binaries": {k: panel.engine.digest(v) for k, v in binaries.items()},
            "inputs": "benchmarks/geometry_comparison/upstream/four_versions/inputs.json",
        },
    )
    with tarfile.open(record / "raw.tar.xz", "w:xz") as t:
        for f in sorted(raw.iterdir()):
            t.add(f, arcname=f.name)
    write_json(record / "independent_coordinates.json", panel.verify(record, len(rows)))


def verify(record):
    roles = json.loads((record / "context.json").read_text())["roles"]
    rows = panel.read(record / "cells.csv")
    independent = panel.verify(record, len(rows))
    assert independent["maximum_RMSD_difference_A"] < 1e-9
    decisions, repeats = evaluate(rows, roles)
    assert decisions == json.loads((record / "decisions.json").read_text())
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)
        with tarfile.open(record / "raw.tar.xz") as tar:
            tar.extractall(path, filter="data")
        specs = fixture_specs(path / "fixtures")
        panel.engine.csvfile(path / "repeats.csv", repeats)
        assert (path / "repeats.csv").read_bytes() == (
            record / "repeats.csv"
        ).read_bytes()
        all_ranks = panel.read(record / "ranks.csv")
        for r in rows:
            key = r["key"]
            cmd = json.loads((path / (key + ".argv.json")).read_text())
            assert int(cmd[cmd.index("--max_evals") + 1]) == int(r["cap"])
            assert int(cmd[cmd.index("--seed") + 1]) == int(r["seed"])
            assert (path / (key + ".log")).is_file()
            if r["status"] == "ok":
                f = path / (key + ".pdbqt")
                assert panel.engine.digest(f) == r["pool_sha256"]
                _, q, _, ref = specs[r["query"] + "-" + r["receiver"]]
                measured = panel.engine.replay.reciprocal.measure(f, q["serial"], ref)
                stored = [float(s["rmsd"]) for s in all_ranks if s["key"] == key]
                assert len(measured) == len(stored) == int(r["modes"])
                assert max(abs(a - b) for a, b in zip(measured, stored)) < 1e-9
    print(
        f"Verified {len(rows)} timings, {len(repeats)} paired repeats and {len(all_ranks)} raw poses."
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    s = p.add_subparsers(dest="mode", required=True)
    cfg = s.add_parser("run")
    for key in ("builds", "work", "record"):
        cfg.add_argument(key, type=lambda s: Path(s).resolve())
    cfg.add_argument("--candidate", type=lambda s: Path(s).resolve())
    s.add_parser("verify").add_argument("record", type=Path)
    a = vars(p.parse_args())
    mode = a.pop("mode")
    run(**a) if mode == "run" else verify(**a)
