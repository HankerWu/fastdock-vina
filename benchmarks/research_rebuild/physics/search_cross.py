"""Frozen coarse-shortlist × exact CHARMM water-number reranking; secondary."""

import argparse
import csv
import json
import resource
import time
from collections import defaultdict
from pathlib import Path

import numpy as np

from study import write_table
from waterfield import Occupancies, WaterField


def run(source, search, out):
    tick = time.process_time(), time.perf_counter()
    data = np.load(source / "prepared/inputs.npz")
    base = data["wet_base"]
    field = WaterField(source / "prepared/wet.xml.gz", data["wet_water"], base)
    occupied = Occupancies(field.couplings)
    xyz = np.load(search / "coordinates.npz")["xyz_nm"]
    with (search / "poses.csv").open() as stream:
        grouped = defaultdict(list)
        for row in csv.DictReader(stream):
            grouped[(int(row["seed"]), row["arm"])].append(row)
    rows, cells, count = [], [], 0
    for (seed, arm), poses in sorted(grouped.items()):
        selected = sorted(poses, key=lambda p: (float(p["coarse_kJ_mol"]), int(p["id"])))[:9]
        free, errors = [], []
        for row in selected:
            idx = int(row["id"])
            pos = base.copy()
            pos[-xyz.shape[1]:] = xyz[idx]
            h, pairs = field.one_body(pos)
            count += pairs
            free.append(occupied.free_energies(float(row["hard_kJ_mol"]), h))
            diff = xyz[idx][data["heavy"]] * 10 - data["ref_A"]
            err = np.sqrt(np.square(diff).sum(axis=2).mean(axis=1)).min()
            np.testing.assert_allclose(err, float(row["sym_rmsd_A"]), rtol=0, atol=1e-11)
            errors.append(err)
        free, errors = np.array(free), np.array(errors)
        for n in range(20):
            rank = np.argsort(free[:,n], kind="stable")
            rmsd = errors[rank]
            winner = int(selected[rank[0]]["id"])
            cells.append((seed, arm, n, winner, rmsd[0], min(rmsd[:3]), min(rmsd[:5]), rmsd.min(),
                          rmsd[0]-rmsd.min(), int(rmsd[0]>5)))
            rows.extend((seed,arm,n,selected[i]["id"],j+1,free[i,n],errors[i]) for j,i in enumerate(rank))
    assert len(cells)==80 and len(rows)==720
    write_table(out/"new_search_layers.csv", ("seed","arm","N","winner","top1_A","best3_A","best5_A",
                "oracle_A","regret_A","severe_gt5"), cells)
    write_table(out/"new_search_ranks.csv.gz", ("seed","arm","N","id","rank","F_kJ_mol","rmsd_A"),rows)
    (out/"new_search_cost.json").write_text(json.dumps(dict(
        poses=36, masks=36*(2**19), solute_water_atom_pairs=count, cross_water_atom_pairs=field.water_pair_count,
        new_whole_system_E=0, new_whole_system_G=0,
        wall_s=time.perf_counter()-tick[1],cpu_s=time.process_time()-tick[0],
        peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss), indent=2)+"\n")


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("source","search","out"):
        parser.add_argument(key,type=Path)
    run(**vars(parser.parse_args()))
