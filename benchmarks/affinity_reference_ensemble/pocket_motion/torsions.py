"""Stationary overdamped Langevin sampling of coupled pocket-side-chain librations."""

from collections import defaultdict

import numpy as np
from scipy.spatial import cKDTree

# Rigid rotations about CA-CB preserve the peptide anchors and bonded rings.
RESIDUES = {
    "ARG",
    "ASN",
    "ASP",
    "ASH",
    "GLN",
    "GLU",
    "GLH",
    "HIS",
    "HID",
    "HIE",
    "HIP",
    "HSD",
    "HSE",
    "HSP",
    "ILE",
    "LEU",
    "LYS",
    "LYN",
    "MET",
    "PHE",
    "SER",
    "THR",
    "TRP",
    "TYR",
    "VAL",
}
ANCHORS = {"N", "CA", "C", "O", "OXT", "CB", "H", "HN", "H1", "H2", "H3", "HA"}


def network(lines, center, cfg):
    rows = [l for l in lines if l.startswith(("ATOM  ", "HETATM"))]
    xyz = np.asarray([[float(l[i : i + 8]) for i in (30, 38, 46)] for l in rows])
    heavy = np.array([l.split()[-1] not in ("HD", "H", "HS") for l in rows])
    ids = [l[17:27] for l in rows]
    residues = defaultdict(dict)
    for i, l in enumerate(rows):
        if l[17:20].strip() in RESIDUES:
            name = l[12:16].strip()
            if name in residues[ids[i]]:
                raise ValueError(f"Duplicate {ids[i]} {name}")
            residues[ids[i]][name] = i
    assignment = np.full(len(rows), -1, dtype=int)
    jac = np.zeros_like(xyz)
    axes = []
    origins = []
    labels = []
    for label, atoms in residues.items():
        if not {"CA", "CB"} <= atoms.keys():
            continue
        group = [i for name, i in atoms.items() if name not in ANCHORS]
        side = [i for i in group if heavy[i]]
        if (
            not side
            or min(np.linalg.norm(xyz[side] - center, axis=1)) > cfg["pocket_radius_A"]
        ):
            continue
        origin = xyz[atoms["CB"]]
        axis = origin - xyz[atoms["CA"]]
        axis = axis / np.linalg.norm(axis)
        assignment[group] = len(axes)
        jac[group] = np.cross(axis, xyz[group] - origin)
        axes.append(axis)
        origins.append(origin)
        labels.append(label)
    if not axes:
        raise ValueError("No complete rotatable side chains in this pocket")
    # Laplacian of the linearized inter-residue contact lengths, in torsion space.
    hids = np.flatnonzero(heavy)
    ij = cKDTree(xyz[hids]).query_pairs(cfg["contact_cutoff_A"], output_type="ndarray")
    i, j = hids[ij].T
    res = np.asarray(ids)
    use = ((assignment[i] >= 0) | (assignment[j] >= 0)) & (res[i] != res[j])
    i, j = i[use], j[use]
    r = xyz[i] - xyz[j]
    dist = np.linalg.norm(r, axis=1)
    unit = r / dist[:, None]
    grad = np.zeros((len(i), len(axes)))
    for a, sign in [(i, 1), (j, -1)]:
        valid = np.flatnonzero(assignment[a] >= 0)
        grad[valid, assignment[a[valid]]] += sign * np.sum(
            unit[valid] * jac[a[valid]], axis=1
        )
    weights = cfg["spring_kcal_A2"] * (1 - (dist / cfg["contact_cutoff_A"]) ** 2) ** 2
    rt = 0.00198720425864083 * cfg["T_K"]
    k0 = rt / np.radians(cfg["isolated_rms_deg"]) ** 2
    K = k0 * np.eye(len(axes)) + grad.T @ (weights[:, None] * grad)
    return (
        xyz,
        assignment,
        np.asarray(origins),
        np.asarray(axes),
        labels,
        K,
        k0,
        (i, j, dist),
    )


def sample(lines, center, cfg, folder):
    xyz, assignment, origins, axes, labels, K, k0, contacts = network(
        lines, center, cfg
    )
    eig, Q = np.linalg.eigh(K)
    rt = 0.00198720425864083 * cfg["T_K"]
    sigma = np.sqrt(rt / eig)
    decay = np.exp(-cfg["stride_ps"] * eig / (cfg["free_relaxation_ps"] * k0))
    noise = sigma * np.sqrt(1 - decay**2)
    angles = []
    for seed in cfg["replica_seeds"]:
        rng = np.random.default_rng(seed)
        z = rng.normal(size=len(Q)) * sigma
        for _ in range(cfg["frames_per_replica"]):
            z = decay * z + noise * rng.normal(size=len(Q))
            angles.append(Q @ z)
    angles = np.array(angles)
    idx = np.flatnonzero(assignment >= 0)
    g = assignment[idx]
    arm = xyz[idx] - origins[g]
    cross = np.cross(axes[g], arm)
    radial = arm - axes[g] * np.sum(axes[g] * arm, axis=1)[:, None]
    theta = angles[:, g, None]
    frames = xyz[idx] + np.sin(theta) * cross + (np.cos(theta) - 1) * radial
    assert np.allclose(
        np.linalg.norm(frames - origins[g], axis=2),
        np.linalg.norm(arm, axis=1),
        atol=1.0e-10,
    )
    emp = np.std(angles, axis=0)
    exact = np.sqrt(np.diag((Q * sigma**2) @ Q.T))
    i, j, d = contacts
    check = (d >= 2.5) & (d <= 5)
    ratios = []
    clashes = []
    for frame in frames:
        all_xyz = xyz.copy()
        all_xyz[idx] = frame
        new = np.linalg.norm(all_xyz[i[check]] - all_xyz[j[check]], axis=1)
        ratios.append(np.min(new / d[check]))
        clashes.append(np.sum(new < 2.0))
    folder.mkdir(exist_ok=True, parents=True)
    np.savez_compressed(
        folder / "trajectory.npz",
        angles_rad=angles,
        labels=labels,
        K=K,
        initial_A=xyz[idx],
        atom_index=idx,
        origins_A=origins,
        axes=axes,
        angle_index=g,
    )
    with (folder / "frames.bin").open("wb") as f:
        np.array([len(xyz), len(idx), len(frames)], dtype="=u4").tofile(f)
        idx.astype("=u4").tofile(f)
        xyz[idx].astype("=f8").tofile(f)
        frames.astype("=f8").tofile(f)
    return {
        "n_angles": len(labels),
        "n_atoms": len(xyz),
        "n_moving": len(idx),
        "frames": len(angles),
        "n_contacts": len(d),
        "max_displacement_A": np.linalg.norm(frames - xyz[idx], axis=2).max(),
        "mean_rms_deg": np.degrees(emp).mean(),
        "expected_rms_deg": np.degrees(exact).mean(),
        "cov_trace_ratio": np.sum(emp**2) / sum(exact**2),
        "max_angle_deg": np.degrees(abs(angles)).max(),
        "min_distance_ratio": min(ratios),
        "max_new_clashes": max(clashes),
        "frames_with_new_clashes": np.count_nonzero(clashes),
    }


if __name__ == "__main__":
    import argparse
    import json
    from pathlib import Path

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receptor", type=Path, help="prepared rigid receptor PDBQT")
    parser.add_argument("config", type=Path, help="sampling configuration JSON")
    parser.add_argument(
        "out", type=Path, help="destination for frames.bin and trajectory.npz"
    )
    parser.add_argument(
        "--center", nargs=3, type=float, required=True, metavar=("X", "Y", "Z")
    )
    args = parser.parse_args()
    stats = sample(
        args.receptor.read_text().splitlines(),
        np.array(args.center),
        json.loads(args.config.read_text()),
        args.out,
    )
    print(json.dumps(stats, indent=2, default=lambda value: value.item()))
