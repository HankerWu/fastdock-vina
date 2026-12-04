"""Smooth residue contact fingerprints for a fixed ligand in a fluctuating pocket."""

import argparse
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from scipy.special import expit

CHANNELS = ("carbon", "nitrogen", "oxygen", "halogen", "other")
IGNORED = {"H", "HD", "HS", "G0", "G1", "G2", "G3"}


def coordinates(lines):
    return np.array([[float(line[i : i + 8]) for i in (30, 38, 46)] for line in lines])


def atom_class(kind):
    if kind in {"C", "A"} or kind.startswith("CG"):
        return "carbon"
    if kind in {"N", "NA", "NS"}:
        return "nitrogen"
    if kind in {"O", "OA", "OS"}:
        return "oxygen"
    if kind in {"F", "Cl", "Br", "I"}:
        return "halogen"
    return "other"


class Pocket:
    def __init__(self, receptor, frame_file, center):
        lines = [
            line
            for line in receptor.read_text().splitlines()
            if line.startswith(("ATOM  ", "HETATM"))
        ]
        xyz = coordinates(lines)
        heavy = np.array([l.split()[-1] not in IGNORED for l in lines])
        labels = np.array([l[17:27] for l in lines])
        self.residues = np.unique(
            labels[heavy & (np.linalg.norm(xyz - center, axis=1) <= 12.0)]
        )
        indices = np.flatnonzero(heavy & np.isin(labels, self.residues))
        indices = indices[np.argsort(labels[indices], kind="stable")]
        _, self.starts = np.unique(labels[indices], return_index=True)
        with frame_file.open("rb") as stream:
            n_atoms, n_mobile, n_frames = map(int, np.fromfile(stream, "=u4", 3))
            mobile = np.fromfile(stream, "=u4", n_mobile)
            initial = np.fromfile(stream, "=f8", 3 * n_mobile).reshape(-1, 3)
            if n_atoms != len(lines) or not np.array_equal(initial, xyz[mobile]):
                raise ValueError("Receptor and frame atom coordinates differ")
            mobile_xyz = np.fromfile(stream, "=f8").reshape(n_frames, n_mobile, 3)
        # Row 0 is the rigid receptor. Each subsequent row is one stationary sample.
        self.xyz = np.broadcast_to(xyz[indices], (1 + n_frames, len(indices), 3)).copy()
        _, dest, source = np.intersect1d(indices, mobile, return_indices=True)
        self.xyz[1:, dest] = mobile_xyz[:, source]

    def profiles(self, pool):
        """Return one row per receptor frame, with residue-major, chemistry-minor columns."""
        lines = []
        for line in pool.read_text().splitlines():
            if line == "ENDMDL":
                break
            if (
                line.startswith(("ATOM  ", "HETATM"))
                and line.split()[-1] not in IGNORED
            ):
                lines.append(line)
        if not lines:
            raise ValueError(f"No ligand atoms in first pose of {pool}")
        xyz = coordinates(lines)
        types = np.array([atom_class(line.split()[-1]) for line in lines])
        matrix = np.zeros((len(self.xyz), len(self.starts), len(CHANNELS)))
        for i, channel in enumerate(CHANNELS):
            subset = xyz[types == channel]
            if len(subset):
                closest, _ = cKDTree(subset).query(self.xyz)
                distances = np.minimum.reduceat(closest, self.starts, axis=1)
                matrix[:, :, i] = expit((4.5 - distances) / 0.5)
        return matrix.reshape(len(matrix), -1)


def contact_kernel(profiles):
    """Tanimoto kernel between nonnegative, nonzero mean contact vectors."""
    products = profiles @ profiles.T
    norms = np.diag(products)
    if np.any(norms <= 0):
        raise ValueError("A contact profile is empty")
    return products / (norms[:, None] + norms[None, :] - products)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receptor", type=Path)
    parser.add_argument("frames", type=Path)
    parser.add_argument("pool", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--center", nargs=3, type=float, required=True)
    args = parser.parse_args()
    pocket = Pocket(args.receptor, args.frames, np.array(args.center))
    contacts = pocket.profiles(args.pool)
    np.savez_compressed(
        args.output,
        residues=pocket.residues,
        channels=CHANNELS,
        static=contacts[0],
        sampled=contacts[1:].mean(axis=0),
    )
