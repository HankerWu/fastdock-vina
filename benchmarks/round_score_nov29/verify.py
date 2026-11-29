"""Verify accepted moves, every tested lattice node, coordinate identities and summaries offline."""

import argparse
import itertools
import json
import math
import re
import tarfile
import tempfile
from collections import defaultdict
from pathlib import Path

import numpy as np
from driver import HERE, PRIOR, coordinates, digest, read, summarize
from structure import FOUR, ROOT


def references():
    info = json.loads((FOUR / "inputs.json").read_text())
    archive = ROOT / info["archive"]
    assert digest(archive.read_bytes()) == info["sha256"]
    with tarfile.open(archive) as tar:
        structures = {}
        for pdb, files in info["inputs"].items():
            data = tar.extractfile(pdb + "/preparation.json").read()
            assert digest(data) == files["preparation.json"]
            structures[pdb] = json.loads(data)
    return structures


def reference_in_field(query, receiver, field):
    mapped = np.asarray(query["mapped"])
    if field == "cognate":
        return mapped
    keys = sorted(query["ca"].keys() & receiver["ca"].keys())
    keys = [
        k
        for k in keys
        if all(
            np.linalg.norm(np.array(m["ca"][k]) - m["center"]) < 14
            for m in (query, receiver)
        )
    ]
    x, y = (np.array([m["ca"][k] for k in keys]) for m in (query, receiver))
    # Independent SVD of the pocket C-alpha cross-covariance (driver uses SciPy Rotation).
    u, _, vt = np.linalg.svd((x - x.mean(0)).T @ (y - y.mean(0)))
    rotation = u @ np.diag([1.0, 1.0, np.linalg.det(u @ vt)]) @ vt
    return (mapped - x.mean(0)) @ rotation + y.mean(0)


def rmsd(block, serials, ref):
    xyz = coordinates(block)
    pose = np.array([xyz[s] for s in serials])
    return np.sqrt(np.sum((ref - pose) ** 2, axis=(1, 2)).min() / len(serials))


def replay_trace(lines):
    energies, path, end = defaultdict(dict), defaultdict(list), {}
    for line in lines.splitlines():
        fields = line.split()
        if not fields or fields[0] not in ("E", "A", "F"):
            continue
        kind, index = fields[0], int(fields[1])
        shift = tuple(map(int, fields[-4:-1]))
        value = float(fields[-1])
        if kind == "E":
            assert shift not in energies[index]
            energies[index][shift] = value
        elif kind == "A":
            path[index].append((int(fields[2]), shift, value))
        else:
            assert index not in end
            end[index] = (shift, value)
    origin = (0, 0, 0)
    for i, e in energies.items():
        node = origin
        evaluated = {origin}
        actions = []
        if not math.isfinite(e[origin]):
            assert evaluated == set(e) and i not in end and not path[i]
            continue
        for step in (400, 200, 100, 50):
            while True:
                neighbors = [node]
                for axis, sign in itertools.product(range(3), (-1, 1)):
                    trial = tuple(
                        v + (step * sign if k == axis else 0)
                        for k, v in enumerate(node)
                    )
                    if sum(v * v for v in trial) <= 1000**2:
                        neighbors.append(trial)
                evaluated.update(neighbors)
                best = min(neighbors, key=e.__getitem__)
                if best == node:
                    break
                actions.append((step, best, e[best]))
                node = best
        assert evaluated == set(e) and actions == path[i] and end[i] == (node, e[node])
    return energies, end


def verify(out):
    rows = read(out / "poses.csv")
    idx = {(x["query"], x["receiver"], x["field"], x["id"]): x for x in rows}
    receipt = json.loads((out / "receipts.json").read_text())
    assert len(rows) == len(idx) == 1300
    checked, all_calls, valid_calls = set(), 0, 0
    structures = references()
    independent = {
        (c["query"], c["receiver"], c["field"], c["id"]): c
        for c in read(out / "cli.csv")
    }
    assert len(independent) == 12
    with (
        tarfile.open(out / "raw.tar.xz") as raw,
        tarfile.open(PRIOR / "results/raw.tar.xz") as prev,
    ):
        for job in receipt["launches"]:
            q, r, f = (job[k] for k in ("query", "receiver", "field"))
            ref = reference_in_field(structures[q], structures[r], f)
            serials = structures[q]["serial"]
            base = f"end/{q}-{r}/{f}"
            log = raw.extractfile(base + "/trace.log").read()
            assert digest(log) == job["stdout_sha256"]
            evaluated, ends = replay_trace(log.decode())
            assert len(evaluated) == len(job["order"])
            for i, uid in enumerate(job["order"]):
                key = (q, r, f, uid)
                assert key not in checked
                checked.add(key)
                row, e = idx[key], evaluated[i]
                start = prev.extractfile(f"coordinates/{q}-{r}/{f}/{uid}.pdbqt").read()
                assert digest(start) == row["start_sha256"]
                assert (
                    abs(rmsd(start.decode(), serials, ref) - float(row["start_rmsd"]))
                    < 2e-10
                )
                valid = sum(map(math.isfinite, e.values()))
                all_calls += len(e)
                valid_calls += valid
                assert (
                    int(row["calls"]) == len(e)
                    and int(row["outside_box"]) == len(e) - valid
                )
                if i not in ends:
                    assert row["status"] == "start_outside_box"
                    continue
                s, v = ends[i]
                assert v == float(row["end_score"]) and e[(0, 0, 0)] == float(
                    row["start_score"]
                )
                if key in independent:
                    cross = independent.pop(key)
                    stdout = raw.extractfile(base + f"/{i}.cli").read()
                    assert digest(stdout) == cross["stdout_sha256"]
                    native = float(
                        re.search(
                            rb"Estimated Free Energy of Binding\s*:\s*([-\d.]+)", stdout
                        )[1]
                    )
                    assert (
                        native == float(cross["cli"])
                        and v == float(cross["probe"])
                        and abs(native - v) < 0.000501
                    )
                endpoint = raw.extractfile(base + f"/{i}.pdbqt").read()
                assert digest(endpoint) == row["end_sha256"]
                assert (
                    abs(rmsd(endpoint.decode(), serials, ref) - float(row["end_rmsd"]))
                    < 2e-10
                )
                old, new = coordinates(start.decode()), coordinates(endpoint.decode())
                assert old.keys() == new.keys()
                for serial in old:
                    assert (
                        tuple(round(d * 1000) for d in new[serial] - old[serial]) == s
                    )
                assert math.isclose(
                    math.sqrt(sum(v * v for v in s)) / 1000, float(row["shift_length"])
                )
    assert (
        not independent
        and checked == set(idx)
        and receipt["energy_requests"] == all_calls
        and receipt["admitted_energy_evaluations"] == valid_calls
    )
    for row in rows:
        for k in ("start_rmsd", "end_rmsd", "start_score", "end_score"):
            if row[k]:
                row[k] = float(row[k])
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        summarize(rows, folder)
        for name in ("pools.csv", "pairs.csv", "crystal.csv"):
            assert (folder / name).read_bytes() == (out / name).read_bytes()
    print(
        f"{len(checked)} starts, {all_calls} direct-score requests, {valid_calls} in-domain evaluations; all recorded paths and endpoints recovered."
    )


def compare_repeat(first, second):
    for name in ("poses.csv", "pairs.csv", "pools.csv", "crystal.csv"):
        assert (first / name).read_bytes() == (second / name).read_bytes()
    identical = []
    for filename in ("receipts.json", "cli.csv"):
        if filename.endswith("json"):
            runs = [
                json.loads((d / filename).read_text())["launches"]
                for d in (first, second)
            ]
            stable = (
                "query",
                "receiver",
                "field",
                "receptor_sha256",
                "ligand_sha256",
                "center",
                "order",
                "stdout_sha256",
            )
        else:
            runs = [read(d / filename) for d in (first, second)]
            # The CLI prints absolute working paths in the header.
            stable = ("query", "receiver", "field", "id", "role", "cli", "probe")
        for a, b in zip(*runs, strict=True):
            assert all(a[k] == b[k] for k in stable)
        identical.append(len(runs[0]))
    print(
        f"Four scientific tables, {identical[0]} complete native probe traces, {identical[1]} independent CLI endpoint scores replicated."
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("results", type=Path, nargs="?", default=HERE / "results")
    p.add_argument("--repeat", type=Path)
    args = p.parse_args()
    verify(args.results)
    if args.repeat:
        compare_repeat(args.results, args.repeat)
