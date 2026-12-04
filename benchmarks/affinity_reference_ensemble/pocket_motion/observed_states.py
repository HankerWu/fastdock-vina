"""Compress a short, aligned pocket trajectory and combine state-conditional scores."""
from pathlib import Path
import sys

import numpy as np
from scipy.spatial.distance import pdist, squareform

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
from score_receptor_ensemble import soft_minimum


def two_medoids(aligned_xyz):
    """Exact two-medoid squared RMSD objective for small sets of aligned MD frames."""
    frames = np.asarray(aligned_xyz, dtype=float)
    n, atoms, _ = frames.shape
    if n < 2 or atoms == 0:
        raise ValueError("Two medoids require at least two nonempty frames")
    squared = squareform(pdist(frames.reshape(n, -1), metric="sqeuclidean")) / atoms
    best_cost = np.inf
    for first in range(n-1):
        costs = np.minimum(squared[first], squared[first+1:]).sum(axis=1)
        offset = int(np.argmin(costs))
        if costs[offset] < best_cost:
            best_cost = costs[offset]
            medoids = [first, first+1+offset]
    nearest = np.argmin(squared[medoids], axis=0)
    if np.unique(nearest).size != 2:
        raise ValueError("Two distinct pocket geometries are required")
    return np.array(medoids), nearest, np.sqrt(squared)


def population_score(scores, populations, rt):
    """Return the mixture score and normalized contributions along the last (state) axis."""
    weights = np.asarray(populations, dtype=float)
    values = np.asarray(scores, dtype=float)
    if (not np.isfinite(rt) or rt <= 0 or weights.ndim != 1 or values.shape[-1] != len(weights)
            or not np.all(np.isfinite(values)) or not np.all(np.isfinite(weights)) or np.any(weights < 0)
            or not np.isclose(weights.sum(), 1)):
        raise ValueError("Expected positive RT and a normalized state distribution matching the scores")
    rows = values.reshape(-1, len(weights))
    energies = np.empty(len(rows))
    contributions = np.empty_like(rows)
    for index, row in enumerate(rows):
        energies[index], contributions[index] = soft_minimum(row, weights, rt)
    return energies.reshape(values.shape[:-1]), contributions.reshape(values.shape)
