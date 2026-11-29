"""Post hoc comparison of the previously registered sweep-diameter rule with first near hunts."""

import argparse
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
BENCH = HERE.parents[1]
sys.path.insert(0, str(BENCH / "exploration_allocation"))
from analyze_trace import rows, save, workers


def measure(serial, events, reference):
    order = [serial.index(i) for i in reference["serial"]]
    assert len(order) == len(serial) == len(set(order))
    maps = np.asarray(reference["mappings"])
    population = [None] * 8
    minimum = np.inf
    first_collapse = first_hit = None
    sweeps = 0
    hits = 0
    for i, event in enumerate(events):
        assert i == event["step"]
        if i > 0 and i % 8 == 0:
            # The trigger reads incumbent hunt states before the target's proposal.
            # Slots retain pre-save conformations even when the save path relaxes further.
            assert all(x is not None for x in population)
            x = np.asarray(population)
            squared = np.sum((x[:, None] - x[None, :]) ** 2, axis=-1).mean(axis=-1)
            diameter = np.sqrt(squared.max())
            sweeps += 1
            minimum = min(minimum, diameter)
            if diameter <= 0.375 and first_collapse is None:
                first_collapse = i
        xyz = event["xyz"]
        rmsd = np.sqrt(
            np.mean(np.sum((xyz[order] - maps) ** 2, axis=-1), axis=-1)
        ).min()
        if rmsd <= 2.0:
            hits += 1
            if first_hit is None:
                first_hit = i
        if event["accepted"]:
            population[i % 8] = xyz
    return dict(
        hunts=len(events),
        sweep_boundaries=sweeps,
        minimum_diameter_A=minimum,
        first_collapse_step=first_collapse,
        near_hunts=hits,
        first_near_step=first_hit,
    )


def run(out):
    old = BENCH / "exploration_allocation/trace"
    scout = HERE.parent / "scout"
    folders = {
        "de": (old / "de", old / "de_extended"),
        "scout": (scout / "trace-initial", scout / "trace-extended"),
    }
    observed = {
        (r["query"], r["receiver"], r["seed"], int(r["worker"])): r
        for r in rows(HERE / "workers.csv")
    }
    results = []
    for arm, paths in folders.items():
        keys = set()
        for folder in paths:
            for row in rows(folder / "manifest.csv"):
                name = row["name"]
                ref = json.loads((folder / (name + ".references.json")).read_text())
                for worker, (serial, steps) in enumerate(
                    workers(folder / (name + ".txt.gz")), 1
                ):
                    key = (row["query"], row["receiver"], row["seed"], worker)
                    assert key not in keys
                    keys.add(key)
                    m = measure(serial, steps, ref)
                    if arm == "scout":
                        earlier = observed[key]
                        assert int(earlier["near"]) == m["near_hunts"]
                        assert (
                            int(earlier["first_step"])
                            if earlier["first_step"]
                            else None
                        ) == m["first_near_step"]
                    results.append(
                        dict(
                            arm=arm,
                            query=key[0],
                            receiver=key[1],
                            seed=key[2],
                            worker=key[3],
                            **m,
                        )
                    )
        assert keys == observed.keys()
    save(out, results)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path)
    args = p.parse_args()
    with TemporaryDirectory() as d:
        path = args.output or Path(d) / "collapse.csv"
        run(path)
        if not args.output:
            assert path.read_bytes() == (HERE / "collapse.csv").read_bytes()
            print(
                "Verified sweep diameters and near hunts in 24 DE and 24 persistent-scout workers."
            )
