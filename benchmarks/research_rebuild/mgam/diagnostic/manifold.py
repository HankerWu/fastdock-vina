"""Project a known target onto the *prepared* PDBQT kinematic manifold."""

import argparse
import csv
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.spatial.distance import pdist
from scipy.spatial.transform import Rotation
from scipy.stats import qmc
from study import digest, error, execute, freeze_template, positions, write


class Tree:
    def __init__(self, text):
        atoms = positions(text)
        self.serial = list(atoms)
        self.x = np.array(list(atoms.values()))
        self.index = {s: i for i, s in enumerate(self.serial)}
        self.tree = []
        stack = []
        self.fragments = {}
        for line in text.splitlines():
            if line.startswith("BRANCH"):
                aa, bb = map(int, line.split()[1:])
                self.tree.append((self.index[aa], self.index[bb], []))
                stack.append(len(self.tree) - 1)
            elif line.startswith("ENDBRANCH"):
                stack.pop()
            elif line.startswith(("ATOM", "HETATM")):
                i = self.index[int(line[6:11])]
                self.fragments.setdefault(stack[-1] if stack else -1, []).append(i)
                for j in stack:
                    self.tree[j][2].append(i)
        assert not stack
        self.tree = [(aa, bb, np.array(ix)) for aa, bb, ix in self.tree]
        assert all(bb in ix and aa not in ix for aa, bb, ix in self.tree)

    def apply(self, angles):
        co = self.x.copy()
        for rad, (aa, bb, ix) in zip(angles, self.tree, strict=True):
            axis = co[bb] - co[aa]
            axis /= np.linalg.norm(axis)
            co[ix] = (co[ix] - co[aa]) @ Rotation.from_rotvec(
                rad * axis
            ).as_matrix().T + co[aa]
        return co

    def objective(self, angles, indices, ref, return_pose=False):
        co = self.apply(angles)
        mean = co[indices].mean(axis=0)
        center = ref.mean(axis=0)
        u, _, vt = np.linalg.svd((co[indices] - mean).T @ (ref - center))
        rot = u @ np.diag([1, 1, np.linalg.det(u @ vt)]) @ vt
        fitted = (co - mean) @ rot + center
        if return_pose:
            return fitted, rot, center - mean @ rot
        residual = fitted[indices] - ref
        energy = np.sum(residual * residual) / len(indices)
        # Envelope theorem: translations and rotations are stationary at the proper Procrustes fit.
        dEdX = np.zeros(co.shape)
        dEdX[indices] = (2.0 / len(indices)) * residual @ rot.T
        gradient = []
        for aa, bb, ix in self.tree:
            axis = co[bb] - co[aa]
            axis /= np.linalg.norm(axis)
            grad = np.sum(dEdX[ix] * np.cross(axis, co[ix] - co[aa]))
            gradient.append(grad)
        return energy, np.array(gradient)


def render(text, tree, xyz):
    rows = []
    for line in text.splitlines():
        if line.startswith(("ATOM", "HETATM")):
            ind = tree.index[int(line[6:11])]
            line = line[:30] + "".join(f"{v:8.3f}" for v in xyz[ind]) + line[54:]
        rows.append(line)
    return "\n".join(rows) + "\n"


def run(a):
    start = time.perf_counter()
    cpu = time.process_time()
    src = json.loads((a.experiment / "freeze.json").read_text())
    trial = []
    outputs = []
    with (a.diag / "scores.csv").open() as f:
        bank = list(csv.DictReader(f))
    assert (
        digest(a.stable.read_bytes())
        == "7e4628dbde385430af9ba56dd80c9c3384fa75744018517c350cc10f0f985615"
    )
    for task in src["tasks"]:
        case = task["task_id"]
        work = a.out / "raw" / case
        work.mkdir(parents=True, exist_ok=True)
        ligand = a.experiment / "inputs" / task["ligand"]
        receptor = a.experiment / "inputs" / task["receptor"]
        reference = json.loads(
            (a.experiment / "inputs" / task["reference"]).read_text()
        )
        refs = np.array(reference["references"])
        text = ligand.read_text()
        tr = Tree(text)
        ids = [tr.index[i] for i in reference["serials"]]
        dims = len(tr.tree)
        quasi = qmc.Sobol(dims, scramble=True, seed=20261201).random_base2(4)
        starts = np.concatenate((np.zeros((1, dims)), (quasi[:15] * 2 - 1) * np.pi))
        alpha = np.linspace(-0.23, 0.31, dims)
        D = tr.objective(alpha, ids, refs[0])[1]
        fd = []
        for e in np.eye(dims) * 1e-6:
            fd.append(
                (
                    tr.objective(alpha + e, ids, refs[0])[0]
                    - tr.objective(alpha - e, ids, refs[0])[0]
                )
                / 2e-6
            )
        max_grad = float(np.max(np.abs(D - fd)))
        assert max_grad < 1e-6
        best = math.inf
        for m, ref in enumerate(refs):
            for j, angle in enumerate(starts):
                fit = minimize(
                    tr.objective,
                    angle,
                    args=(ids, ref),
                    jac=True,
                    method="L-BFGS-B",
                    options={"maxiter": 150, "gtol": 1e-8, "ftol": 1e-12},
                )
                trial.append(
                    dict(
                        task=case,
                        mapping=m,
                        start=j,
                        success=bool(fit.success),
                        status=int(fit.status),
                        nfev=int(fit.nfev),
                        nit=int(fit.nit),
                        rmsd_A=np.sqrt(fit.fun),
                        angles_rad=json.dumps(fit.x.tolist()),
                    )
                )
                if fit.fun < best:
                    best = fit.fun
                    angles = fit.x.copy()
                    mapping = m
                    winner = j
        xyz, rot, translation = tr.objective(
            angles, ids, refs[mapping], return_pose=True
        )
        out = work / "fit.pdbqt"
        out.write_text(render(text, tr, xyz))
        assert freeze_template(out.read_text()) == freeze_template(text)
        geom = error(out.read_text(), reference)
        assert abs(geom - np.sqrt(best)) < 0.001
        rounded = np.array([positions(out.read_text())[k] for k in tr.serial])
        fdelta = max(
            np.max(np.abs(pdist(rounded[ix]) - pdist(tr.x[ix])))
            for ix in tr.fragments.values()
            if len(ix) > 1
        )
        pre = max(
            np.max(np.abs(pdist(xyz[ix]) - pdist(tr.x[ix])))
            for ix in tr.fragments.values()
            if len(ix) > 1
        )
        assert fdelta <= 0.002 and pre < 1e-11
        original = a.diag / "raw" / case
        bonds = original / "bonds.txt"
        bonds_ix = np.array(
            [
                [tr.index[int(k)] for k in l.split()]
                for l in bonds.read_text().splitlines()
            ]
        )

        def lengths(co):
            return np.linalg.norm(co[bonds_ix[:, 0]] - co[bonds_ix[:, 1]], axis=1)

        bd = float(np.max(np.abs(lengths(rounded) - lengths(tr.x))))
        assert bd <= 0.002 and np.linalg.det(rot) > 0.999999999
        spec = dict(
            seed_start=winner,
            symmetry_map=mapping,
            angles_rad=angles.tolist(),
            row_rotation=rot.tolist(),
            translation_A=translation.tolist(),
            serials=tr.serial,
            fragment_max_A=float(pre),
            rounded_fragment_max_A=float(fdelta),
            rounded_bond_max_A=bd,
            gradient_max_delta=max_grad,
        )
        (work / "fit.json").write_text(json.dumps(spec, indent=2) + "\n")
        flags = [
            arg
            for k in ("center", "size")
            for v in "xyz"
            for arg in ("--" + k + "_" + v, str(task[k + "_" + v]))
        ]
        base = [
            a.stable,
            "--receptor",
            receptor,
            "--cpu",
            "1",
            "--seed",
            "410017",
            *flags,
        ]
        topo = work / "topology.log"
        assert execute([a.probes / "topology", out, bonds], topo) == 0
        assert topo.read_bytes() == (original / "prepared.log").read_bytes()
        local = work / "local.pdbqt"
        assert (
            execute(
                [
                    *base,
                    "--ligand",
                    out,
                    "--ligand_bonds",
                    bonds,
                    "--local_only",
                    "--out",
                    local,
                ],
                work / "local.log",
            )
            == 0
        )
        box = [str(task[k + "_" + v]) for k in ("center", "size") for v in "xyz"]
        assert (
            execute(
                [a.probes / "score", "vina", receptor, ligand, *box, out, local],
                work / "score.log",
            )
            == 0
        )
        lines = [
            l.split()
            for l in (work / "score.log").read_text().splitlines()
            if l.startswith("POSE ")
        ]
        assert len(lines) == 2
        blind = [
            float(r["fixed"])
            for r in bank
            if r["task"] == case and r["role"] == "blind"
        ]
        r = {
            "task": case,
            "n_blind": len(blind),
            "torsions": dims,
            "n_atoms": len(tr.x),
            "n_heavy": len(ids),
            "best_continuous_fit_A": np.sqrt(best),
        }
        for tag, file, row in zip(("fit", "local"), (out, local), lines, strict=True):
            assert freeze_template(file.read_text()) == freeze_template(text)
            sc = float(row[2])
            check = work / (tag + "_cli.log")
            assert (
                execute(
                    [
                        *base,
                        "--ligand",
                        ligand,
                        "--pose_coordinates",
                        file,
                        "--unbound_energy",
                        "0",
                        "--score_only",
                    ],
                    check,
                )
                == 0
            )
            cli = float(
                next(
                    l.split(":")[1].split()[0]
                    for l in check.read_text().splitlines()
                    if l.startswith("Estimated Free Energy")
                )
            )
            assert abs(sc - cli) < 0.00051
            r.update(
                {
                    tag + "_A": error(file.read_text(), reference),
                    tag + "_fixed": sc,
                    tag + "_rank": 1 + sum(e < sc for e in blind),
                    tag + "_minus_best": sc - min(blind),
                }
            )
        outputs.append(r)
    write(a.out / "fits.csv", trial)
    write(a.out / "directions.csv", outputs)
    (a.out / "resource.json").write_text(
        json.dumps(
            dict(
                wall_s=time.perf_counter() - start,
                python_cpu_s=time.process_time() - cpu,
            ),
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for k in ("experiment", "diag", "out", "probes", "stable"):
        p.add_argument("--" + k, type=Path, required=True)
    a = p.parse_args()
    for k in vars(a):
        setattr(a, k, getattr(a, k).resolve())
    run(a)
