"""Paired compound bootstrap and leave-one-molecule sensitivity of the BFGS contrast."""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from evaluate_poses import write

SEED = 901123
DRAWS = 10000


def changes(weights, a, b, minimum):
    mask = weights @ minimum
    all_pairs = weights.sum(axis=1)
    valid = mask > 0
    return {
        "correct_3x_fraction": (weights[valid] @ ((b.credit - a.credit) * minimum)) / mask[valid],
        "gap_mae_kcal_mol": (weights[all_pairs > 0] @ (b.signed_gap_error.abs()-a.signed_gap_error.abs())) / all_pairs[all_pairs > 0],
    }


def evaluate(group, assay):
    a = group[group.engine == "bfgs_pre"].set_index(["stronger", "weaker"]).sort_index()
    b = group[group.engine == "bfgs"].set_index(["stronger", "weaker"]).sort_index()
    if not a.index.is_unique or not a.index.equals(b.index) or not a.fold.equals(b.fold):
        raise ValueError(f"Different paired support for {assay}")
    ids = sorted(set(a.index.get_level_values(0)) | set(a.index.get_level_values(1)))
    n = len(ids)
    index = {name: i for i, name in enumerate(ids)}
    ij = np.array([(index[i], index[j]) for i, j in a.index])
    def pairweights(counts):
        return counts[:,ij[:,0]] * counts[:,ij[:,1]]
    mask = np.asarray(a.fold >= 3, dtype=float)
    point = changes(np.ones((1,len(a))),a,b,mask)
    rng = np.random.default_rng(SEED)
    draws = changes(pairweights(rng.multinomial(n, np.ones(n)/n, size=DRAWS)),a,b,mask)
    leave = changes(pairweights(1-np.eye(n, dtype=int)),a,b,mask)
    for metric in point:
        yield dict(target=a.target.iloc[0], assay=assay, endpoint=a.endpoint.iloc[0], receptor=a.receptor.iloc[0],
                   metric=metric, compounds=n, chemical_pairs=len(a), reliable_3x_pairs=int(sum(mask)),
                   delta=float(point[metric][0]), lo95=float(np.quantile(draws[metric],.025)),
                   hi95=float(np.quantile(draws[metric],.975)), valid_draws=len(draws[metric]),
                   leave_one_min=float(min(leave[metric])), leave_one_max=float(max(leave[metric])))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    out = p.parse_args().output
    directory = HERE.parent / "holdout_round/assay"
    panels = [HERE/"new_panel", HERE/"nuclear_extension", HERE/"bd2_extension", directory]
    inputs = [pd.read_csv(p/a/"pairs.csv") for p in panels for a in ("basic","history")]
    data = pd.concat(inputs, ignore_index=True)
    rows = [row for assay,group in data.groupby("assay") for row in evaluate(group,assay)]
    write(out,rows)


if __name__ == "__main__":
    main()
