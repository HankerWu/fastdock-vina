"""Generate reference-independent directed and uniform rigid starts from blind PDBQT inputs."""
import argparse
import hashlib
import json
import time
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

N = 512
CONTACT = 2.85


def atoms(path):
    lines = path.read_text().splitlines()
    records = [line for line in lines if line.startswith(("ATOM", "HETATM"))]
    xyz = np.array([[float(line[i:i+8]) for i in (30, 38, 46)] for line in records])
    return lines, xyz, np.array([line[77:].strip() for line in records])


def unit(vector):
    return vector / np.linalg.norm(vector)


def heavy(types):
    return ~np.isin(types, ("HD", "H", "HS"))


def acceptors(types):
    return np.isin(types, ("NA", "OA", "SA"))


def donor_bonds(xyz, types):
    donors = np.where(np.isin(types, ("N", "NA", "OA", "O", "S", "SA")))[0]
    tree = cKDTree(xyz[donors])
    out = []
    for h in np.where(types == "HD")[0]:
        distance, j = tree.query(xyz[h])
        if distance < 1.35:
            out.append((donors[j], h))
    return out


def features(xyz, types, center, half):
    mask = heavy(types)
    tree = cKDTree(xyz[mask])
    ids = np.where(mask)[0]
    points = []
    kinds = []
    def add(point, kind):
        if np.all(np.abs(point-center) <= half) and tree.query(point)[0] >= 2:
            points.append(point)
            kinds.append(kind)
    for i, h in donor_bonds(xyz, types):
        if np.all(np.abs(xyz[i]-center) <= half+CONTACT):
            add(xyz[i]+CONTACT*unit(xyz[h]-xyz[i]), "accept")
    for i in np.where(acceptors(types))[0]:
        if np.any(np.abs(xyz[i]-center) > half+CONTACT):
            continue
        neighbors = ids[tree.query_ball_point(xyz[i], 1.9)]
        others = [unit(xyz[i]-xyz[n]) for n in neighbors if n != i]
        if others and np.linalg.norm(np.sum(others, axis=0)) > 1.e-6:
            add(xyz[i]+CONTACT*unit(np.sum(others, axis=0)), "donate")
    return np.array(points), np.array(kinds), tree


def frame(axis):
    z = unit(axis)
    basis = np.eye(3)[np.argmin(np.abs(z))]
    x = unit(np.cross(basis, z))
    return np.column_stack((x, np.cross(z, x), z))


def rigid_start(lines, xyz, path):
    it = iter(xyz)
    output = []
    for line in lines:
        if line.startswith(("ATOM", "HETATM")):
            point = next(it)
            line = line[:30]+''.join(f'{x:8.3f}' for x in point)+line[54:]
        output.append(line)
    path.write_text('\n'.join(output)+'\n')


def generate(task, inputs, seed, arm, dest):
    start_wall = time.monotonic()
    start_cpu = time.process_time()
    dest.mkdir(parents=True, exist_ok=True)
    ligand, receptor = (inputs / task[k] for k in ("ligand", "receptor"))
    lines, xyz, types = atoms(ligand)
    _, protein, ptypes = atoms(receptor)
    center = np.array([task["center_"+a] for a in "xyz"])
    half = np.array([task["size_"+a] for a in "xyz"])/2
    points, kinds, protein_tree = features(protein, ptypes, center, half)
    heavy_xyz = xyz[heavy(types)]
    lig = {"accept": np.where(acceptors(types))[0],
           "donate": np.unique([p for p, h in donor_bonds(xyz, types)]).astype(int)}
    site = {k: np.where(kinds == k)[0] for k in lig}
    trees = {k: cKDTree(points[site[k]]) for k in lig if len(site[k])}
    matches = []
    if arm == "anchor":
        for u, v in combinations(range(len(xyz)), 2):
            duv = np.linalg.norm(xyz[u]-xyz[v])
            if duv < 2.5:
                continue
            first = [i for k in lig if u in lig[k] for i in site[k]]
            second = [i for k in lig if v in lig[k] for i in site[k]]
            for i in first:
                for j in second:
                    separation = np.linalg.norm(points[j]-points[i])
                    if separation >= 2.5 and abs(separation-duv) <= 1:
                        matches.append((u, v, i, j))
        if not matches:
            raise RuntimeError(f"No compatible polar pairs for {task['task_id']}")
    rng = np.random.default_rng(seed)
    rotations, translations = [], []
    trials = 0
    while len(rotations) < N:
        trials += 1
        if trials > 1000000:
            raise RuntimeError("Failed to generate the prescribed in-box domain")
        if arm == "uniform":
            rot = Rotation.random(random_state=rng).as_matrix()
            trans = center+rng.uniform(-half, half)-heavy_xyz.mean(axis=0)@rot.T
        else:
            u, v, i, j = matches[rng.integers(len(matches))]
            target = frame(points[j]-points[i])
            spin = Rotation.from_rotvec([0, 0, rng.uniform(-np.pi, np.pi)]).as_matrix()
            rot = target @ spin @ frame(xyz[v]-xyz[u]).T
            trans = (points[i]+points[j])/2-(xyz[u]+xyz[v])@rot.T/2
        if np.all(np.abs(heavy_xyz@rot.T+trans-center) <= half):
            rotations.append(rot)
            translations.append(trans)
    rotations, translations = np.stack(rotations), np.stack(translations)
    all_xyz = xyz @ rotations.transpose(0, 2, 1) + translations[:, None, :]
    positions = all_xyz[:, heavy(types)]
    distance = protein_tree.query(positions)[0]
    score = 5*np.square(np.maximum(3-distance, 0)).sum(axis=1)
    for i in set(np.concatenate(list(lig.values()))):
        distances = [tree.query(all_xyz[:, i])[0] for k, tree in trees.items() if i in lig[k]]
        if distances:
            score -= np.exp(-np.min(distances, axis=0)**2/2)
    kept = []
    for idx in np.argsort(score, kind="stable"):
        if kept and np.any(np.mean(np.sum((positions[kept]-positions[idx])**2,axis=2),axis=1) < 1.5**2):
            continue
        kept.append(int(idx))
        if len(kept) == 8:
            break
    np.savez_compressed(dest/"poses.npz", rotations=rotations, translations=translations, coarse=score, retained=kept)
    for i, idx in enumerate(kept):
        rigid_start(lines, all_xyz[idx], dest/f"start-{i}.pdbqt")
    info = dict(task=task["task_id"], seed=seed, arm=arm, accepted=N, retained=len(kept), attempted=trials,
                features={k:len(site[k]) for k in site}, matched_pairs=len(matches),
                input_sha256={k:hashlib.sha256((inputs/task[k]).read_bytes()).hexdigest() for k in ("ligand","receptor")},
                wall_s=time.monotonic()-start_wall, cpu_s=time.process_time()-start_cpu)
    (dest/"generation.json").write_text(json.dumps(info,indent=2)+'\n')


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("study", type=Path)
    p.add_argument("work", type=Path)
    args = p.parse_args()
    for task in json.loads((args.study/"freeze.json").read_text())["tasks"]:
        for seed in (410017, 410029):
            for arm in ("anchor", "uniform"):
                generate(task, args.study/"inputs", seed, arm, args.work/task["task_id"]/str(seed)/arm)
