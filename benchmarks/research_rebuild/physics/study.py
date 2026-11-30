"""Rebuild site fields, all 20 canonical partition coefficients, and pose ranks."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import resource
import tarfile
import time
from pathlib import Path

import numpy as np

from waterfield import Occupancies, WaterField


def write_table(path, header, rows):
    out = io.StringIO(newline="")
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(header)
    writer.writerows(rows)
    data = out.getvalue().encode()
    if path.suffix == ".gz":
        data = gzip.compress(data, mtime=0)
    path.write_bytes(data)


def evaluate(source, out):
    tick = time.process_time(), time.perf_counter()
    out.mkdir(parents=True, exist_ok=True)
    required = ["prepared/inputs.npz", "prepared/wet.xml.gz", "raw.tar.xz", "crossover/poses.csv"]
    hashes = {key: hashlib.sha256((source / key).read_bytes()).hexdigest() for key in required}
    data = np.load(source / required[0])
    wet, waters, ids = data["wet_base"], data["wet_water"], data["id"]
    field = WaterField(source / required[1], waters, wet)
    occupied = Occupancies(field.couplings)
    with tarfile.open(source / "raw.tar.xz") as archive:
        stream = archive.extractfile("primary/joint-00-47.npz")
        block = np.load(io.BytesIO(stream.read()))
    np.testing.assert_array_equal(ids, block["ids"])
    wet_mobile = np.delete(np.arange(len(wet)), waters)[block["mobile"]]
    with (source / "crossover/poses.csv").open() as stream:
        reference = {(r["id"], r["field"]): r for r in csv.DictReader(stream) if r["solute"] == "joint"}
    ids = ids.tolist()
    rmsd, dry, wet_expected, h_all, free, counts = [], [], [], [], [], []
    for i, uid in enumerate(ids):
        pos = wet.copy()
        pos[wet_mobile] = block["coordinates"][i]
        lig = pos[-data["ligands"].shape[1]:]
        diff = lig[data["heavy"]]*10 - data["ref_A"]
        rmsd.append(np.sqrt(np.square(diff).sum(axis=2).mean(axis=1)).min())
        dry_row = reference[uid, "dry"]
        assert abs(rmsd[-1] - float(dry_row["rmsd_A"])) < 1e-11
        dry.append(float(dry_row["total_kJ_mol"]))
        wet_expected.append(float(reference[uid, "original_water"]["total_kJ_mol"]))
        h, n = field.one_body(pos)
        counts.append(n)
        h_all.append(h)
        free.append(occupied.free_energies(dry[-1], h))
    free, rmsd, wet_expected = map(np.asarray, (free, rmsd, wet_expected))
    assert np.isfinite(free).all() and free.shape == (47, 20)
    np.testing.assert_array_equal(free[:, 0], dry)
    # Absolute residuals grow with enormous clash energies. Test all 47 relative
    # to their own scales, and separately report the scale at the endpoint winner.
    np.testing.assert_allclose(free[:, -1], wet_expected, rtol=1e-9, atol=2e-5)
    dry_rank = np.argsort(dry, kind="stable")
    np.testing.assert_array_equal(np.argsort(free[:, -1]), np.argsort(wet_expected))
    ranked, cells = [], []
    near = np.flatnonzero(rmsd < 2)
    certificates = []
    for p in near:
        # A single competing pose with greater partition coefficient at every
        # water number also wins the sum for EVERY positive common activity.
        margin = (free[p] - free).min(axis=1)
        margin[p] = -np.inf
        d = int(np.argmax(margin))
        certificates.append([p, d, float(margin[d])])
    for n in range(20):
        rank = np.argsort(free[:, n], kind="stable")
        err = rmsd[rank]
        top, oracle = err[0], err.min()
        cells.append((n, rank[0], top, min(err[:3]), min(err[:5]), oracle, top-oracle,
                      int(np.argmin(err)+1), int(top>5), int(np.sum(err<2)),
                      top-rmsd[dry_rank[0]]))
        ranked.extend((p, n, i+1, free[p,n], rmsd[p]) for i,p in enumerate(rank))
    write_table(out/"poses.csv", ("pose","id","rmsd_A","dry_kJ_mol","wet_reference_kJ_mol"),
                ((i,uid,rmsd[i],dry[i],wet_expected[i]) for i,uid in enumerate(ids)))
    write_table(out/"couplings.csv", ("site_i","site_j","J_kJ_mol"),
                ((i,j,field.couplings[i,j]) for i in range(19) for j in range(i)))
    write_table(out/"solute_water.csv.gz", ("pose","site","h_kJ_mol"),
                ((p,i,h_all[p][i]) for p in range(47) for i in range(19)))
    write_table(out/"rankings.csv.gz", ("pose","N","rank","F_kJ_mol","rmsd_A"), ranked)
    write_table(out/"layers.csv", ("N","winner","top1_A","best3_A","best5_A","oracle_A","regret_A",
                                "oracle_rank","severe_gt5","near_poses","top1_minus_dry_A"), cells)
    write_table(out/"dominance.csv", ("near_pose","competitor","min_margin_kJ_mol"), certificates)
    residuals = np.abs(free[:,-1]-wet_expected)
    with (out/"verification.json").open("w") as f:
        json.dump(dict(source_sha256=hashes, poses=len(ids), sites=19, masks_per_pose=2**19,
                       total_masks=len(ids)*2**19, cross_water_atom_pairs=field.water_pair_count,
                       solute_water_atom_pairs=sum(counts), new_whole_system_E=0, new_whole_system_G=0,
                       max_full_abs_error_kJ_mol=float(residuals.max()),
                       max_full_error_scaled_by_max_1_abs_E=float(np.max(residuals/np.maximum(1,abs(wet_expected)))),
                       full_winner_abs_error_kJ_mol=float(residuals[np.argmin(wet_expected)]),
                       dry_and_full_all_ranks_match=True, primary_winning_layers_below_2A=[
                           c[0] for c in cells[1:-1] if c[2]<2],
                       near_poses_all_strictly_dominated=all(c[2]>1e-7 for c in certificates) and bool(certificates)),
                  f, indent=2)
        f.write("\n")
    with (out/"cost.json").open("w") as f:
        json.dump(dict(cpu_s=time.process_time()-tick[0], wall_s=time.perf_counter()-tick[1],
                       peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                       numpy_version=np.__version__), f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="benchmarks/retinol_response")
    parser.add_argument("out", type=Path)
    evaluate(**vars(parser.parse_args()))
