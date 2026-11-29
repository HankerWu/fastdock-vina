"""Discover and independently confirm four-source CPU budgets on fixed FABP4 directions."""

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
sys.path.insert(0, str(HERE.parent / "gate_cost"))
import timing
from timing import panel, write_json

DIRECTIONS = ("2NNQ-3FR2", "3FR2-2NNQ")
ARMS = ("official", "parent", "stable", "candidate")
CAPS = (4000, 48000)


def times(rows, direction, role, stage, cap):
    group = [
        r
        for r in rows
        if r["query"] + "-" + r["receiver"] == direction
        and r["arm"] == role
        and r["cohort"].startswith(stage)
        and int(r["cap"]) == cap
    ]
    assert len(group) == 3
    if (
        not all(r["status"] == "ok" for r in group)
        or len({r["pool_sha256"] for r in group}) != 1
    ):
        raise ValueError("Non-identical repeats or incomplete output")
    return [float(r["cpu_s"]) for r in group]


def discovery(rows):
    result = {}
    for d in DIRECTIONS:
        endpoints = {
            a: [statistics.median(times(rows, d, a, "discovery", cap)) for cap in CAPS]
            for a in ARMS
        }
        lo, hi = max(v[0] for v in endpoints.values()), min(
            v[1] for v in endpoints.values()
        )
        entry = dict(endpoints=endpoints, intersection=[lo, hi])
        if lo < hi and all(a < b for a, b in endpoints.values()):
            goal = math.sqrt(lo * hi)
            entry.update(
                target=goal,
                caps={
                    arm: round(CAPS[0] + (goal - x) * (CAPS[1] - CAPS[0]) / (y - x))
                    for arm, (x, y) in endpoints.items()
                },
            )
        result[d] = entry
    return result


def confirm(rows, frozen):
    result = {}
    for d, e in frozen.items():
        if "caps" not in e:
            result[d] = {"accepted": False, "reason": "no common discovery interval"}
            continue
        sampled = {
            arm: times(rows, d, arm, "confirmation", cap)
            for arm, cap in e["caps"].items()
        }
        ratios = {a: statistics.median(v) / e["target"] for a, v in sampled.items()}
        repeat = {a: max(v) / min(v) for a, v in sampled.items()}
        paired = {a: ratios["candidate"] / ratios[a] for a in ARMS[:-1]}
        result[d] = dict(
            seconds=sampled,
            target_ratios=ratios,
            repetition_ratios=repeat,
            candidate_to_baseline=paired,
            accepted=all(0.8 <= v <= 1.25 for v in ratios.values())
            and max(repeat.values()) <= 1.25,
        )
    return result


def run(work, out, bins, candidate):
    work.mkdir(parents=True, exist_ok=False)
    out.mkdir(parents=True, exist_ok=False)
    raw = work / "raw"
    raw.mkdir()
    core = max(os.sched_getaffinity(0))
    os.sched_setaffinity(0, {core})
    tick, clock = time.process_time(), time.monotonic()
    timing.DIRECTIONS = DIRECTIONS
    specs = timing.fixture_specs(work / "fixtures")
    binaries = {
        a: (candidate if a == "candidate" else bins / a / "vina").resolve()
        for a in ARMS
    }
    write_json(
        out / "context.json",
        dict(
            core=core,
            prep_cpu_s=time.process_time() - tick,
            prep_wall_s=time.monotonic() - clock,
            prep_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            binary_sha256={a: panel.engine.digest(p) for a, p in binaries.items()},
        ),
    )
    cells, ranks = [], []

    def execute(stage, n, d, a, cap, seed):
        cohort = f"{stage}{n}-{cap}"
        spec = (cohort, *specs[d], seed, cap)
        row, poses = panel.run_cell((a, binaries[a], raw, spec))
        cells.append(row)
        ranks.extend(poses)

    for n in range(3):
        for d in DIRECTIONS:
            for a in ARMS[n:] + ARMS[:n]:
                for cap in (CAPS if n % 2 == 0 else reversed(CAPS)):
                    execute("discovery", n, d, a, cap, 74317)
    frozen = discovery(cells)
    write_json(out / "discovery.json", frozen)
    for n in range(3):
        for d, e in frozen.items():
            if "caps" in e:
                for a in ARMS[n:] + ARMS[:n]:
                    execute("confirmation", n, d, a, e["caps"][a], 93563)
    write_json(out / "confirmation.json", confirm(cells, frozen))
    panel.engine.csvfile(out / "cells.csv", cells)
    panel.engine.csvfile(out / "ranks.csv", ranks)
    with tarfile.open(out / "raw.tar.xz", "w:xz") as arc:
        for f in sorted(raw.iterdir()):
            arc.add(f, arcname=f.name)
    write_json(out / "verification.json", panel.verify(out, len(cells)))


def check(out):
    cells = panel.read(out / "cells.csv")
    frozen = discovery(cells)
    assert frozen == json.loads((out / "discovery.json").read_text())
    assert confirm(cells, frozen) == json.loads((out / "confirmation.json").read_text())
    assert panel.verify(out, len(cells)) == json.loads(
        (out / "verification.json").read_text()
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="action", required=True)
    q = sub.add_parser("run")
    for k in ("work", "out", "bins", "candidate"):
        q.add_argument(k, type=Path)
    sub.add_parser("check").add_argument("out", type=Path)
    kw = vars(p.parse_args())
    {"run": run, "check": check}[kw.pop("action")](**kw)
