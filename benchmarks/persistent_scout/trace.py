"""Check matched first scout actions and measure discovery, retention and rank from all KEAP1 hunts."""

import hashlib
import json
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "exploration_allocation"))
import analyze_trace as trace


def displacement(x, y):
    return np.sqrt(np.mean(np.sum((x - y) ** 2, axis=-1), axis=-1))


def modes(folder, name, row, serial):
    path = folder / (name + ".pdbqt")
    assert hashlib.sha256(path.read_bytes()).hexdigest() == row["pool_sha256"]
    poses = []
    for block in path.read_text().split("ENDMDL")[:-1]:
        atoms = {
            int(l[6:11]): [float(l[i : i + 8]) for i in (30, 38, 46)]
            for l in block.splitlines()
            if l.startswith(("ATOM  ", "HETATM"))
        }
        poses.append([atoms[i] for i in serial])
    return np.asarray(poses)


def evaluate(out):
    with TemporaryDirectory() as temp:
        refs = trace.fresh_references(Path(temp))
    cells = []
    regions = []
    first = {}
    for arm in ("scout", "detached"):
        native = {r["key"]: r for r in trace.rows(HERE / arm / "KEAP1/cells.csv")}
        for part in ("initial", "extended"):
            folder = HERE / arm / ("trace-" + part)
            for row in trace.rows(folder / "manifest.csv"):
                name = row["name"]
                for field in (
                    "pool_sha256",
                    "hunt_evals",
                    "second_evals",
                    "explicit_evals",
                ):
                    assert row[field] == native[row["key"]][field]
                serial, ref = refs[row["query"], row["receiver"]]
                certificate = json.loads(
                    (folder / (name + ".references.json")).read_text()
                )
                assert serial == certificate["serial"] and np.allclose(
                    ref, certificate["mappings"], rtol=0, atol=1e-12
                )
                pool = modes(folder, name, row, serial)
                crystal = displacement(pool[:, None], ref).min(axis=1)
                assert np.allclose(
                    [crystal[0], min(crystal)],
                    [float(row["first"]), float(row["best"])],
                    rtol=0,
                    atol=1e-10,
                )
                log = (folder / (name + ".log")).read_text()
                actions = re.findall(
                    r"Scout first trial alternate=(\d+) action=(\d+) rng_next=(\d+)",
                    log,
                )
                uniforms = re.findall(r"Scout first acceptance=(\S+)", log)
                assert len(actions) == len(uniforms) == 3
                group = dict(
                    arm=arm,
                    query=row["query"],
                    receiver=row["receiver"],
                    seed=row["seed"],
                    hunts=0,
                    near_hunts=0,
                    near_accepted=0,
                    near_sent_to_save=0,
                    near_scout=0,
                    near_differential=0,
                    earliest_worker_step=None,
                    hunt_best=np.inf,
                    accepted_best=np.inf,
                    sent_best=np.inf,
                    regions=0,
                    represented=0,
                    at_top=0,
                    top1=crystal[0],
                    oracle=min(crystal),
                )
                for index, (ids, steps) in enumerate(
                    trace.workers(folder / (name + ".txt.gz"))
                ):
                    assert set(ids) == set(serial) and [
                        h["step"] for h in steps
                    ] == list(range(len(steps)))
                    indices = [ids.index(i) for i in serial]
                    xyz = np.asarray([h["xyz"][indices] for h in steps])
                    # Chunk by worker step to bound temporary arrays on larger ligands.
                    distances = np.asarray([displacement(h, ref).min() for h in xyz])
                    alternate, action, next_word = map(int, actions[index])
                    start = 0 if arm == "scout" else alternate
                    key = (row["query"], row["receiver"], row["seed"], index)
                    common = (
                        xyz[:8].tobytes(),
                        tuple(h["energy"] for h in steps[:8]),
                        alternate,
                        action,
                        next_word,
                        uniforms[index],
                    )
                    fork = dict(
                        origin_index=start,
                        origin_rmsd=distances[start],
                        hunt_rmsd=distances[8],
                        hunt_score=steps[8]["energy"],
                        accepted=int(steps[8]["accepted"]),
                        origin_to_hunt=displacement(xyz[start], xyz[8]),
                    )
                    if arm == "scout":
                        first[key] = [common, fork, xyz[8]]
                    else:
                        assert common == first[key][0], key
                        first[key].extend([fork, displacement(xyz[8], first[key][2])])
                    centers = np.empty_like(xyz)
                    used = 0
                    for h, coordinates, d in zip(steps, xyz, distances, strict=True):
                        step = h["step"]
                        group["hunts"] += 1
                        group["hunt_best"] = min(group["hunt_best"], d)
                        if h["accepted"]:
                            group["accepted_best"] = min(group["accepted_best"], d)
                        if h["saved"]:
                            group["sent_best"] = min(group["sent_best"], d)
                        if d <= 2:
                            group["near_hunts"] += 1
                            group["near_scout"] += int(step >= 8 and step % 8 == 0)
                            group["near_differential"] += int(
                                step >= 8 and step % 8 != 0
                            )
                            group["near_accepted"] += int(h["accepted"])
                            group["near_sent_to_save"] += int(h["saved"])
                            prev = group["earliest_worker_step"]
                            group["earliest_worker_step"] = (
                                step if prev is None else min(prev, step)
                            )
                        if used and np.any(
                            displacement(centers[:used], coordinates) <= 2
                        ):
                            continue
                        centers[used] = coordinates
                        used += 1
                        md = displacement(pool, coordinates)
                        rep, top = int(min(md) <= 2), int(md[0] <= 2)
                        group["regions"] += 1
                        group["represented"] += rep
                        group["at_top"] += top
                        regions.append(
                            dict(
                                arm=arm,
                                query=row["query"],
                                receiver=row["receiver"],
                                seed=row["seed"],
                                worker=index + 1,
                                step=step,
                                crystal_rmsd=d,
                                accepted=int(h["accepted"]),
                                sent_to_save=int(h["saved"]),
                                nearest_rank=int(md.argmin()) + 1,
                                published_distance=min(md),
                                top_distance=md[0],
                                represented=rep,
                                at_top=top,
                            )
                        )
                assert index == 2
                cells.append(group)
    matched = []
    for (query, receiver, seed, worker), (common, a, _, b, delta) in sorted(
        first.items()
    ):
        matched.append(
            dict(
                query=query,
                receiver=receiver,
                seed=seed,
                worker=worker + 1,
                alternate=common[2],
                action=common[3],
                rng_next=common[4],
                acceptance_draw=common[5],
                endpoint_distance=delta,
                **{"scout_" + k: v for k, v in a.items()},
                **{"detached_" + k: v for k, v in b.items()},
            )
        )
    assert len(matched) == 24 and len(cells) == 16
    trace.save(out / "first_trials.csv", matched)
    trace.save(out / "trace_cells.csv", cells)
    trace.save(out / "regions.csv", regions)


if __name__ == "__main__":
    evaluate(Path(sys.argv[1]))
