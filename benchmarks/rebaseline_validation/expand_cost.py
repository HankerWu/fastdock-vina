"""Calibrate using only runtime and evaluate two untouched confirmation seeds."""

import argparse
import json
import os
import statistics
import tarfile
from pathlib import Path

from cost import ARMS, DIRECTIONS, panel, timing, write_json

SEEDS = (101113, 101117)


def calibrate(measure):
    result = {}
    for direction in DIRECTIONS:
        target = measure(direction, "official", 12000)
        caps = {"official": 12000}
        for arm in ARMS[1:]:
            cap = 12000
            value = measure(direction, arm, cap)
            upward = value < target
            if value == target:
                caps[arm] = cap
                continue
            while True:
                next_cap = 2 * cap if upward else cap // 2
                if not 750 <= next_cap <= 384000:
                    break
                next_value = measure(direction, arm, next_cap)
                if (
                    min(value, next_value) <= target <= max(value, next_value)
                    and value != next_value
                ):
                    caps[arm] = round(
                        cap + (target - value) * (next_cap - cap) / (next_value - value)
                    )
                    break
                cap, value = next_cap, next_value
        result[direction] = dict(
            target=target, caps=caps, feasible=set(caps) == set(ARMS)
        )
    return result


def medians(rows, d, a, cap, seed):
    sel = [
        r
        for r in rows
        if r["arm"] == a
        and r["query"] + "-" + r["receiver"] == d
        and int(r["seed"]) == seed
        and int(r["cap"]) == cap
    ]
    assert len(sel) == 3 and all(r["status"] == "ok" for r in sel)
    assert len({r["pool_sha256"] for r in sel}) == 1
    return [float(r["cpu_s"]) for r in sel]


def confirmation(data, frozen, seeds=SEEDS):
    result = {}
    for d, v in frozen.items():
        result[d] = {}
        if not v["feasible"]:
            continue
        for seed in seeds:
            times = {a: medians(data, d, a, cap, seed) for a, cap in v["caps"].items()}
            ratios = {a: statistics.median(x) / v["target"] for a, x in times.items()}
            cross = {a: ratios["candidate"] / ratios[a] for a in ARMS[:-1]}
            repeats = {a: max(x) / min(x) for a, x in times.items()}
            ok = (
                all(0.8 <= r <= 1.25 for r in [*ratios.values(), *cross.values()])
                and max(repeats.values()) <= 1.25
            )
            result[d][str(seed)] = dict(
                accepted=ok,
                cpu_s=times,
                target_ratios=ratios,
                candidate_to_baseline=cross,
                repetition_ratios=repeats,
            )
    return result


def run(work, out, bins, candidate, discovery_seed=101111, seeds=SEEDS):
    from time import monotonic, process_time
    import resource

    work.mkdir(parents=True, exist_ok=False)
    out.mkdir(parents=True, exist_ok=False)
    raw = work / "raw"
    raw.mkdir()
    core = max(os.sched_getaffinity(0))
    os.sched_setaffinity(0, {core})
    timing.DIRECTIONS = DIRECTIONS
    start, wall = process_time(), monotonic()
    specs = timing.fixture_specs(work / "fixtures")
    binaries = {
        a: (candidate if a == "candidate" else bins / a / "vina").resolve()
        for a in ARMS
    }
    write_json(
        out / "context.json",
        dict(
            core=core,
            prep_cpu_s=process_time() - start,
            prep_wall_s=monotonic() - wall,
            peak_prep_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            binary_sha256={
                a: panel.engine.digest(path) for a, path in binaries.items()
            },
        ),
    )
    cells, ranks = [], []

    def repeat(d, a, cap, seed):
        for i in range(3):
            spec = (f"budget{i}-{cap}", *specs[d], seed, cap)
            row, poses = panel.run_cell((a, binaries[a], raw, spec))
            cells.append(row)
            ranks.extend(poses)
        return statistics.median(medians(cells, d, a, cap, seed))

    frozen = calibrate(lambda d, a, cap: repeat(d, a, cap, discovery_seed))
    write_json(out / "discovery.json", frozen)
    for seed in seeds:
        for d, v in frozen.items():
            if v["feasible"]:
                for a, cap in v["caps"].items():
                    repeat(d, a, cap, seed)
    write_json(out / "confirmation.json", confirmation(cells, frozen, seeds))
    panel.engine.csvfile(out / "cells.csv", cells)
    panel.engine.csvfile(out / "ranks.csv", ranks)
    with tarfile.open(out / "raw.tar.xz", "w:xz") as arc:
        for f in sorted(raw.iterdir()):
            arc.add(f, arcname=f.name)
    write_json(out / "verification.json", panel.verify(out, len(cells)))


def check(out, discovery_seed=101111, seeds=SEEDS):
    rows = panel.read(out / "cells.csv")
    frozen = calibrate(
        lambda d, a, cap: statistics.median(medians(rows, d, a, cap, discovery_seed))
    )
    assert frozen == json.loads((out / "discovery.json").read_text())
    assert confirmation(rows, frozen, seeds) == json.loads(
        (out / "confirmation.json").read_text()
    )
    assert panel.verify(out, len(rows)) == json.loads(
        (out / "verification.json").read_text()
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="action", required=True)
    q = sub.add_parser("run")
    for name in ("work", "out", "bins", "candidate"):
        q.add_argument(name, type=Path)
    sub.add_parser("check").add_argument("out", type=Path)
    kw = vars(p.parse_args())
    {"run": run, "check": check}[kw.pop("action")](**kw)
