"""Rigid retinol-pose diagnostics on a finite lattice (distances in nm)."""

import argparse
import csv
import gzip
import hashlib
import heapq
import json
import resource
import tarfile
import time
from itertools import product
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np
from scipy.spatial.distance import cdist
from scipy.spatial.transform import Rotation

STEP = 0.15
SIDE = 16
KEEP = 9
CORNERS = np.array(list(product(range(2), repeat=3)))
LATTICE = np.array(list(product(range(SIDE), repeat=3)))
SEEDS = (20261129, 20261130)


def read_force(path):
    with gzip.open(path) as stream:
        f = {f.get("name"): f for f in ET.parse(stream).find("Forces")}
    coul, lj = f["NonbondedForce"], f["LennardJones"]
    assert float(coul.get("rfDielectric")) == 1 and float(lj.get("cutoff")) == 1.2
    assert (
        float(lj.get("switchingDistance")) == 1
        and lj.get("useSwitchingFunction") == "1"
    )
    q = np.array([float(p.get("q")) for p in coul.find("Particles")])
    assert all(float(p.get("eps")) == 0 for p in coul.find("Particles"))
    ty = np.array([int(p.get("param1")) for p in lj.find("Particles")])
    for exc in [
        coul.find("Exceptions"),
        lj.find("Exclusions"),
        f["LennardJones14"].find("Bonds"),
    ]:
        assert all(
            (int(p.get("p1")) < len(q) - 51) == (int(p.get("p2")) < len(q) - 51)
            for p in exc
        )
    tables = {}
    for node in lj.find("Functions"):
        n = int(node.get("xsize"))
        tab = np.array([float(x.get("v")) for x in node.find("Values")]).reshape(n, n)
        np.testing.assert_array_equal(tab, tab.T)
        tables[node.get("name")] = tab
    return q, ty, tables["acoef"], tables["bcoef"]


def switching(r):
    x = np.clip((r - 1) / 0.2, 0, 1)
    return 1 - x**3 * (10 - 15 * x + 6 * x * x)


class PairField:
    """One channel per distinct (charge, LJ type) in the ligand."""

    def __init__(self, receptor, parameters):
        self.receptor = receptor
        self.q, self.types, self.a, self.b = parameters
        self.n = len(receptor)
        assert len(self.q) == self.n + 51
        pairs = list(zip(self.q[self.n :], self.types[self.n :]))
        self.channels = sorted(set(pairs))
        self.channel_ids = np.array([self.channels.index(p) for p in pairs])

    def grid(self, origin, extent):
        sites = np.indices((extent,) * 3).reshape(3, -1).T * STEP + origin
        out = np.empty((len(self.channels), len(sites)))
        for start in range(0, len(sites), 256):
            block = sites[start : start + 256]
            dist = cdist(block, self.receptor)
            i, j = np.where(dist < 1.2)
            r = dist[i, j]
            coul = (
                138.935456
                * self.q[j]
                * (1 / np.sqrt(r * r + 0.05**2) - 1 / np.sqrt(1.2**2 + 0.05**2))
            )
            sw = switching(r)
            for channel, (q, ty) in enumerate(self.channels):
                a, b = self.a[ty, self.types[j]], self.b[ty, self.types[j]]
                soft = np.divide(a, b, out=np.zeros_like(a), where=b != 0)
                inv6 = 1 / np.maximum(r**6 + 0.5 * soft, 1e-40)
                val = q * coul + sw * (a * inv6 - b) * inv6
                out[channel, start : start + len(block)] = np.bincount(
                    i, weights=val, minlength=len(block)
                )
        return out.reshape((len(self.channels),) + (extent,) * 3)

    def hard(self, xyz):
        dist = cdist(xyz, self.receptor)
        i, j = np.where(dist < 1.2)
        r = dist[i, j]
        inv6 = 1 / r**6
        a, b = (
            self.a[self.types[self.n + i], self.types[j]],
            self.b[self.types[self.n + i], self.types[j]],
        )
        lj = switching(r) * (a * inv6 - b) * inv6
        coul = 138.935456 * self.q[self.n + i] * self.q[j] * (1 / r - 1 / 1.2)
        return float(np.sum(lj + coul)), len(r)


def pyramid(field):
    # levels[s][c,i,j,k] is a forward s x s x s channel minimum.
    levels = {1: field}
    k = 1
    while k < SIDE:
        prev = levels[k]
        for axis in (1, 2, 3):
            left = [slice(None)] * 4
            right = left.copy()
            left[axis] = slice(None, -k)
            right[axis] = slice(k, None)
            prev = np.minimum(prev[tuple(left)], prev[tuple(right)])
        k *= 2
        levels[k] = prev
    return levels


class Orientation:
    def __init__(self, xyz, channels, margin, levels):
        self.levels = levels
        offset = xyz / STEP + margin
        floor = np.floor(offset).astype(int)
        fraction = offset - floor
        weights = np.prod(
            np.where(
                CORNERS[None, :, :], fraction[:, None, :], 1 - fraction[:, None, :]
            ),
            axis=2,
        )
        self.weights = weights.ravel()
        self.channel = np.repeat(channels, 8)
        self.vertices = (floor[:, None, :] + CORNERS).reshape(-1, 3)
        self.indices = {}
        for span, field in levels.items():
            self.indices[span] = np.ravel_multi_index(
                (self.channel, *self.vertices.T), field.shape
            )

    def lower(self, locs, span):
        field = self.levels[span]
        shifts = np.asarray(locs) @ np.array(
            [field.shape[2] * field.shape[3], field.shape[3], 1]
        )
        values = field.ravel()[shifts[:, None] + self.indices[span]]
        return (values * self.weights).sum(axis=1)

    def enumerate(self):
        energies = np.concatenate(
            [self.lower(chunk, 1) for chunk in np.array_split(LATTICE, 16)]
        )
        return energies

    def bounded(self):
        heap = [(self.lower([[0, 0, 0]], SIDE)[0], (0, 0, 0), SIDE)]
        counts = {1: 0, 2: 0, 4: 0, 8: 0, SIDE: 1}
        best = []
        while heap:
            bound, cell, span = heapq.heappop(heap)
            if len(best) >= KEEP and bound > best[KEEP - 1][0]:
                break
            if span == 1:
                best.append((bound, cell))
                continue
            half = span // 2
            locs = CORNERS * half + cell
            for child, val in zip(locs, self.lower(locs, half)):
                heapq.heappush(heap, (val, tuple(map(int, child)), half))
            counts[half] += len(locs)
        best.sort()
        return best[:KEEP], counts


def canonical(conformer, heavy):
    z = conformer - conformer[heavy].mean(axis=0)
    atoms = z[heavy]
    x = atoms[1] - atoms[0]
    x /= np.linalg.norm(x)
    for v in atoms[2:] - atoms[0]:
        y = v - x * np.dot(v, x)
        if np.linalg.norm(y) > 1e-8:
            y /= np.linalg.norm(y)
            break
    else:
        raise ValueError("Cannot construct ligand frame")
    return z @ np.stack([x, y, np.cross(x, y)]).T


def clocks():
    return np.array([time.perf_counter(), time.process_time()])


def csv_out(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def execute(benches, out):
    out.mkdir(parents=True, exist_ok=True)
    prep = benches / "retinol_response/prepared"
    manifest = json.loads((prep.parent / "manifest.json").read_text())
    for name in ("inputs.npz", "dry.xml.gz"):
        assert (
            hashlib.sha256((prep / name).read_bytes()).hexdigest()
            == manifest["prepared/" + name]
        )
    data = np.load(prep / "inputs.npz")
    heavy = data["heavy"]
    index = np.argsort(data["id"])[0]
    frame = canonical(data["ligands"][index], heavy)
    with tarfile.open(benches / "local_response_round/raw.tar.xz") as f:
        center = (
            np.array(
                json.load(f.extractfile("./fixtures/3FMZ/preparation.json"))["center"]
            )
            * 0.1
        )
    origin = center - (SIDE - 1) * STEP / 2
    margin = int(np.ceil(np.linalg.norm(frame, axis=1).max() / STEP)) + 1
    physics = PairField(data["dry_base"][:-51], read_force(prep / "dry.xml.gz"))
    cost = {
        k: np.zeros(2)
        for k in (
            "field",
            "pyramid",
            "bounds",
            "exhaustive",
            "random",
            "hard",
            "coordinates",
        )
    }
    start = clocks()
    field = physics.grid(origin - margin * STEP, SIDE + 2 * margin + 1)
    cost["field"] += clocks() - start
    start = clocks()
    levels = pyramid(field)
    cost["pyramid"] += clocks() - start
    rotations = Rotation.create_group("O").as_matrix()
    rows, coords, counts = [], [], []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        rotation = Rotation.random(random_state=rng).as_matrix()
        for j, r in enumerate(rotations):
            xyz = frame @ (rotation @ r).T
            orient = Orientation(xyz, physics.channel_ids, margin, levels)
            start = clocks()
            best, tally = orient.bounded()
            cost["bounds"] += clocks() - start
            start = clocks()
            energies = orient.enumerate()
            ordered = np.argsort(energies, kind="stable")[:KEEP]
            expected = [tuple(p) for p in LATTICE[ordered]]
            assert expected == [p for _, p in best], (seed, j, expected, best)
            np.testing.assert_allclose(
                [e for e, _ in best], energies[ordered], atol=1e-8, rtol=1e-12
            )
            cost["exhaustive"] += clocks() - start
            start = clocks()
            random_ids = rng.choice(len(LATTICE), size=tally[1], replace=False)
            random_cells = LATTICE[random_ids]
            random_scores = orient.lower(random_cells, 1)
            random_best = sorted(
                (e, tuple(p)) for e, p in zip(random_scores, random_cells)
            )[:KEEP]
            cost["random"] += clocks() - start
            counts.append(
                dict(
                    seed=seed,
                    rotation=j,
                    exhaustive=len(LATTICE),
                    **{f"span{k}": v for k, v in tally.items()},
                )
            )
            for arm, selected in (("bound", best), ("random", random_best)):
                for e, p in selected:
                    start = clocks()
                    co = xyz + origin + np.array(p) * STEP
                    hard, pairs = physics.hard(co)
                    cost["hard"] += clocks() - start
                    h = len(coords)
                    coords.append(co)
                    rows.append(
                        {
                            "id": h,
                            "seed": seed,
                            "arm": arm,
                            "rotation": j,
                            "tx": p[0],
                            "ty": p[1],
                            "tz": p[2],
                            "coarse_kJ_mol": float(e),
                            "hard_kJ_mol": hard,
                            "hard_pairs": pairs,
                        }
                    )
    start = clocks()
    xyz = np.array(coords)
    np.savez_compressed(out / "coordinates.npz", xyz_nm=xyz)
    # Reference matrices are opened only after the complete blind candidate banks and energies exist.
    delta = xyz[:, None, heavy, :] * 10 - data["ref_A"][None, :, :, :]
    rms = np.sqrt(np.sum(delta * delta, axis=-1).mean(axis=-1)).min(axis=1)
    for row, v in zip(rows, rms):
        row["sym_rmsd_A"] = float(v)
    csv_out(out / "poses.csv", rows)
    csv_out(out / "calls.csv", counts)
    cost["coordinates"] += clocks() - start
    receipt = {
        "conformer": str(data["id"][index]),
        "origin_nm": origin.tolist(),
        "grid_shape": field.shape,
        "step_nm": STEP,
        "margin": margin,
        "process_peak_RSS_KiB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "stage_wall_cpu_seconds": {k: v.tolist() for k, v in cost.items()},
        "G": 0,
        "independent_directions": 1,
    }
    (out / "run.json").write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("benchmarks", type=Path)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    execute(a.benchmarks, a.out)
