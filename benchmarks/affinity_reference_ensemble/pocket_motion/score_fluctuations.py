"""Add pocket-fluctuation scores to frozen native poses from score_frames CSV."""

import argparse
import csv
from pathlib import Path
import sys

import numpy as np
from scipy.special import logsumexp

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
from score_receptor_ensemble import GAS_CONSTANT_KCAL
from select_zinc_pose import read_models, read_score_header


def fluctuation_scores(delta, rt):
    """Evaluate exact, linear and second-order corrections across the final axis."""
    scores = -delta / rt
    log_mass = logsumexp(scores, axis=-1)
    mean = delta.mean(axis=-1)
    return {
        "integral": -rt * (log_mass - np.log(delta.shape[-1])),
        "mean": mean,
        "second_order": mean - delta.var(axis=-1) / (2 * rt),
        "effective_frames": np.exp(2 * log_mass - logsumexp(2 * scores, axis=-1)),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("energies", type=Path, help="CSV written by score_frames")
    parser.add_argument("pools", type=Path, nargs="+", help="native PDBQT pools in score_frames argument order")
    parser.add_argument("--temperature", type=float, default=298.15, help="temperature in kelvin")
    args = parser.parse_args()
    if not np.isfinite(args.temperature) or args.temperature <= 0:
        parser.error("Temperature must be positive and finite")
    expected = []
    for index, pool in enumerate(args.pools):
        for rank, lines in read_models(pool.read_text().splitlines()).items():
            record = read_score_header(rank, lines)
            if record["pro_score"] is not None:
                parser.error("Use native Vina pose pools")
            expected.append((index, rank, record["native_score"]))
    a = np.loadtxt(args.energies, ndmin=2, delimiter=",")
    if a.shape[1] < 5 or not np.isfinite(a).all() or not np.array_equal(a[:, :2], [x[:2] for x in expected]):
        parser.error("Frame energies must correspond to the supplied native pose pools in model order")
    native = np.array([x[2] for x in expected])
    info = fluctuation_scores(a[:, 4:], GAS_CONSTANT_KCAL * args.temperature)
    columns = ["pool", "rank", "native", "ensemble", "mean_only", "second_order", "effective_frames"]
    writer = csv.writer(sys.stdout)
    writer.writerow(columns)
    writer.writerows(zip(a[:, 0].astype(int), a[:, 1].astype(int), native, native + info["integral"],
                         native + info["mean"], native + info["second_order"], info["effective_frames"]))


if __name__ == "__main__":
    main()
