"""Retrospective lower bound from independent proper rotations of rigid heavy fragments."""

import argparse
import csv
import json
import tarfile
from pathlib import Path

import numpy as np

from replay import atom_data


def groups(text, heavy):
    stack = ["root"]
    pieces = {}
    for line in text.splitlines():
        if line.startswith("BRANCH"):
            stack.append(line)
        elif line.startswith("ENDBRANCH"):
            stack.pop()
        elif line.startswith(("ATOM  ", "HETATM")):
            atom = int(line[6:11])
            if atom in heavy:
                pieces.setdefault(stack[-1], []).append(atom)
    assert stack == ["root"] and sorted(
        v for group in pieces.values() for v in group
    ) == sorted(heavy)
    return list(pieces.values())


def run(a):
    rows = []
    with tarfile.open(a.original) as upstream, tarfile.open(a.diag) as new:

        def read(ar, name):
            return ar.extractfile(name).read().decode()

        for task in json.loads(read(upstream, "freeze.json"))["tasks"]:
            key = task["task_id"]
            lig = read(upstream, "inputs/" + task["ligand"])
            ref = json.loads(read(upstream, "inputs/" + task["reference"]))
            serials = ref["serials"]
            _, x = atom_data(lig)
            pieces = groups(lig, set(serials))
            errs = []
            for co in ref["references"]:
                y = dict(zip(serials, co, strict=True))
                ss = []
                for ids in pieces:
                    X = np.array([x[k] for k in ids])
                    X -= X.mean(axis=0)
                    Y = np.array([y[k] for k in ids])
                    Y -= Y.mean(axis=0)
                    u, _, vt = np.linalg.svd(X.T @ Y)
                    rot = u @ np.diag([1, 1, np.linalg.det(u @ vt)]) @ vt
                    ss.append(float(np.sum((X @ rot - Y) ** 2)))
                errs.append(np.sqrt(sum(ss) / len(serials)))
            _, yr = atom_data(read(new, "raw/" + key + "/reference.pdbqt"))
            edges = [
                tuple(map(int, l.split()))
                for l in read(new, "raw/" + key + "/bonds.txt").splitlines()
            ]
            diffs = [
                abs(
                    np.linalg.norm(np.array(x[i]) - x[j])
                    - np.linalg.norm(np.array(yr[i]) - yr[j])
                )
                for i, j in edges
                if i in serials and j in serials
            ]
            rows.append(
                {
                    "task": key,
                    "disjoint_rigid_heavy_fragments": len(pieces),
                    "largest_heavy_fragment": max(map(len, pieces)),
                    "fragment_relaxation_lower_bound_A": min(errs),
                    "max_heavy_bond_length_change_A": max(diffs),
                }
            )
    with a.out.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("original", type=Path)
    p.add_argument("diag", type=Path)
    p.add_argument("out", type=Path)
    run(p.parse_args())
