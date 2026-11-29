"""Independently evaluate preserved Cartesian stages, near-pose survival, and first DE/restart differences."""

import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import numpy as np
from analyze_trace import addstage, rmsd_reader
from build_search_trace import ENGINES
from fixed_pools import BASE, CASES, metrics, run


def events(path):
    traces = []
    for line in path.open():
        row = line.rstrip("\n").split("\t")
        op = row[0]
        if op == "T":
            traces.append((hashlib.sha256(row[1].encode()).hexdigest(), []))
            continue
        ix = int(row[1])
        steps = traces[-1][1]
        if op == "P":
            if ix != len(steps):
                raise ValueError("Discontinuous proposal number")
            steps.append({})
        if ix != len(steps) - 1:
            raise ValueError("Stage out of sequence")
        steps[ix][op] = row
    return traces


def state(step, phase):
    row = step.get(phase, [])
    if phase == "P" and row:
        return row[4:]
    return row


def main(a):
    tasks = {
        t["task_id"]: t
        for f in (BASE / "holdout_round/inputs/tasks.csv", BASE / "panel/tasks.csv")
        for t in run.rows(f)
    }
    cells, stages, divergences = [], [], []
    for task_id in sorted(
        {r["task"] for r in json.loads((a.raw / "receipts.json").read_text())}
    ):
        task = tasks[task_id]
        data = a.data if task_id in CASES else a.holdout_data
        measure = rmsd_reader(task, data)
        serials, refs = metrics.references(data / task["reference"])
        site = a.raw / task_id
        frames = {}
        allranks = {}
        for engine in ENGINES:
            path = site / engine
            frames[engine] = events(path / "events.tsv")
            ranks = list(metrics.models(path / "pose.pdbqt", serials))
            allranks[engine] = [
                float(
                    np.sqrt(np.mean(np.sum((refs - xyz) ** 2, axis=-1), axis=1).min())
                )
                for _, _, xyz in ranks
            ]
        k = min(map(len, allranks.values()))
        for engine, traces in frames.items():
            if len(traces) != 3:
                raise ValueError("Unexpected trajectory count")
            total = defaultdict(list)
            for t, (rng, steps) in enumerate(traces, 1):
                samples = defaultdict(list)
                previous, saved = set(), {}
                for i, s in enumerate(steps):
                    for name, phase in (
                        ("proposal", "P"),
                        ("hunt", "H"),
                        ("save", "D"),
                    ):
                        if phase in s:
                            # Geometry is the last column, in input PDBQT heavy-atom order.
                            r = measure([None] * 8 + [s[phase][4]])
                            samples[name].append(r)
                            if phase == "H" and "A" in s:
                                samples["accepted"].append(r)
                            if phase == "D":
                                saved[i] = r
                    if "M" in s:
                        current = set(map(int, s["M"][2:]))
                        samples["inserted"].extend(
                            saved[v] for v in sorted(current - previous)
                        )
                        samples["evicted"].extend(
                            saved[v] for v in sorted(previous - current)
                        )
                        previous = current
                samples["terminal_pool"] = [saved[v] for v in sorted(previous)]
                row = dict(
                    case=task_id,
                    engine=engine,
                    trajectory=t,
                    initial_mt_state_sha256=rng,
                )
                for phase in (
                    "proposal",
                    "hunt",
                    "accepted",
                    "save",
                    "inserted",
                    "evicted",
                    "terminal_pool",
                ):
                    addstage(row, phase, samples[phase])
                    total[phase].extend(samples[phase])
                stages.append(row)
            row = dict(
                case=task_id,
                engine=engine,
                common_k=k,
                published=len(allranks[engine]),
                top1_A=allranks[engine][0],
                common_oracle_A=min(allranks[engine][:k]),
                all_oracle_A=min(allranks[engine]),
            )
            for phase in total:
                addstage(row, phase, total[phase])
            cells.append(row)
        for i, ((clock, old), (clock2, new)) in enumerate(
            zip(frames["de"], frames["blind"]), 1
        ):
            row = dict(
                case=task_id,
                trajectory=i,
                initial_mt_equal=clock == clock2,
                de_steps=len(old),
                blind_steps=len(new),
                compared=min(len(old), len(new)),
                first_changed_step=None,
                first_changed_phase=None,
            )
            for j, (x, y) in enumerate(zip(old, new)):
                changed = next(
                    (
                        p
                        for p in ("P", "H", "A", "D", "M")
                        if state(x, p) != state(y, p)
                    ),
                    None,
                )
                if changed:
                    row.update(first_changed_step=j, first_changed_phase=changed)
                    break
            divergences.append(row)
    a.out.mkdir(parents=True, exist_ok=True)
    for name, rows in (
        ("search_cells", cells),
        ("search_stages", stages),
        ("renewal_divergences", divergences),
    ):
        metrics.write(a.out / (name + ".csv"), rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("raw", "data", "holdout-data", "out"):
        p.add_argument("--" + k, type=Path, required=True)
    main(p.parse_args())
