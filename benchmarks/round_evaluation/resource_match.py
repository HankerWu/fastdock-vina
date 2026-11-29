"""Use timing-only discovery and new confirmation streams for six source-locked programs."""

import argparse
import json
import os
import resource
import statistics as st
import sys
import tarfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "rebaseline_validation"))
import expand_cost as timing

ROLES = ("official", "parent", "stable", "differential", "blind", "candidate")
SEEDS = (291409, 291419)
DISCOVERY = 291401
COUNTS = ("hunt_evals", "second_evals", "explicit_evals")
OUT = HERE / "cost"
timing.ARMS = ROLES
panel = timing.panel
panel.engine.PRO_COUNTERS += ("differential", "blind")


def ratios(values):
    return max(values) / min(values)


def matched(arms, cpu, relative, repeat):
    return all(
        a in cpu
        and 0.8 <= relative[a] <= 1.25
        and 0.8 <= cpu[a] <= 1.25
        and repeat[a] <= 1.25
        for a in arms
    )


def decisions(rows, frozen):
    decisions = {}
    for direction, spec in frozen.items():
        decisions[direction] = {}
        caps = spec["caps"]
        for seed in SEEDS:
            times = {
                a: timing.medians(rows, direction, a, cap, seed)
                for a, cap in caps.items()
            }
            medians = {a: st.median(v) for a, v in times.items()}
            relative = {a: n / spec["target"] for a, n in medians.items()}
            repeat = {a: ratios(v) for a, v in times.items()}
            cpu = (
                {a: medians["candidate"] / sec for a, sec in medians.items()}
                if "candidate" in caps
                else {}
            )
            group = [
                r
                for r in rows
                if int(r["seed"]) == seed
                and r["query"] + "-" + r["receiver"] == direction
                and r["cohort"].startswith("budget0-")
            ]
            eg = {
                r["arm"]: sum(int(r[k]) for k in COUNTS)
                for r in group
                if r["hunt_evals"]
            }

            pair = matched(("blind", "candidate"), cpu, relative, repeat)
            eg_ratio = (
                eg["candidate"] / eg["blind"]
                if "candidate" in eg and "blind" in eg
                else None
            )
            decisions[direction][str(seed)] = {
                "all_six_cpu": matched(ROLES, cpu, relative, repeat),
                "adaptive_blind_cpu": pair,
                "adaptive_blind_cpu_eg": pair and 0.8 <= eg_ratio <= 1.25,
                "adaptive_blind_eg_ratio": eg_ratio,
                "missing_caps": sorted(set(ROLES) - caps.keys()),
                "target_ratios": relative,
                "cpu_s": times,
                "candidate_to_comparator": cpu,
                "repeat_ratios": repeat,
                "total_eg": eg,
            }
    return decisions


def run(work, binaries):
    work.mkdir(parents=True, exist_ok=False)
    OUT.mkdir(exist_ok=False)
    raw = work / "raw"
    raw.mkdir()
    core = max(os.sched_getaffinity(0))
    os.sched_setaffinity(0, {core})
    timing.timing.DIRECTIONS = timing.DIRECTIONS
    cpu, clock = time.process_time(), time.monotonic()
    fixtures = timing.timing.fixture_specs(work / "fixtures")
    timing.write_json(
        OUT / "context.json",
        {
            "core": core,
            "prep_cpu_s": time.process_time() - cpu,
            "prep_wall_s": time.monotonic() - clock,
            "prep_peak_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            "binary_sha256": {a: panel.engine.digest(b) for a, b in binaries.items()},
        },
    )
    rows, ranks = [], []

    def measure(d, a, cap, seed):
        for i in range(3):
            row, modes = panel.run_cell(
                (a, binaries[a], raw, (f"budget{i}-{cap}", *fixtures[d], seed, cap))
            )
            rows.append(row)
            ranks.extend(modes)
        return st.median(timing.medians(rows, d, a, cap, seed))

    frozen = timing.calibrate(lambda d, a, cap: measure(d, a, cap, DISCOVERY))
    timing.write_json(OUT / "discovery.json", frozen)
    for seed in SEEDS:
        for d, spec in frozen.items():
            for a, cap in spec["caps"].items():
                measure(d, a, cap, seed)
    panel.engine.csvfile(OUT / "cells.csv", rows)
    panel.engine.csvfile(OUT / "ranks.csv", ranks)
    with tarfile.open(OUT / "raw.tar.xz", "w:xz") as tar:
        for f in sorted(raw.iterdir()):
            tar.add(f, arcname=f.name)
    timing.write_json(OUT / "confirmation.json", decisions(rows, frozen))
    timing.write_json(OUT / "verification.json", panel.verify(OUT, len(rows)))


def verify():
    rows = panel.read(OUT / "cells.csv")
    frozen = timing.calibrate(
        lambda d, a, cap: st.median(timing.medians(rows, d, a, cap, DISCOVERY))
    )
    assert frozen == json.loads((OUT / "discovery.json").read_text())
    assert decisions(rows, frozen) == json.loads(
        (OUT / "confirmation.json").read_text()
    )
    assert panel.verify(OUT, len(rows)) == json.loads(
        (OUT / "verification.json").read_text()
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=("run", "verify"))
    p.add_argument("paths", nargs="*", type=lambda x: Path(x).resolve())
    a = p.parse_args()
    if a.action == "run":
        work, *paths = a.paths
        run(work, dict(zip(ROLES, paths, strict=True)))
    else:
        verify()
