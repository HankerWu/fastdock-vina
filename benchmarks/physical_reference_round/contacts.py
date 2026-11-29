"""Explain frozen native/MMFF winner switches by the atom pairs producing the 14-7 term."""

import argparse
from pathlib import Path

import numpy as np
from evaluate import ligand, parameters, pools, read, receptor, write
from scipy.spatial.distance import cdist

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("candidate_dir", type=Path)
    p.add_argument("work", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    args.work.mkdir(exist_ok=False)
    rows = []
    cells = {
        (r["query"], r["scorer"]): r
        for r in read(args.output / "cells.csv")
        if r["source"] == "historical"
    }
    poses = {
        (r["query"], r["id"]): r
        for r in read(args.output / "poses.csv")
        if r["source"] == "historical"
    }
    for fx, q, r, ref, active, jobs, hashes in pools(args.work, args.candidate_dir):
        query, receiver = q["pdb"], r["pdb"]
        rec = receptor(fx / receiver / "chain-A.pdb")
        R = rec.GetConformer().GetPositions()
        rec_h = np.array([a.GetAtomicNum() == 1 for a in rec.GetAtoms()])
        for arm in ("native", "mmff1"):
            uid = cells[query, arm]["winner"]
            orig = poses[query, uid]
            lig, _ = ligand(active[uid])
            radius, eps, _ = parameters(rec, lig)
            lig_h = np.array([a.GetAtomicNum() == 1 for a in lig.GetAtoms()])
            d = cdist(R, lig.GetConformer().GetPositions())
            x = d / radius
            vd = eps * (1.07 / (x + 0.07)) ** 7 * (1.12 / (x**7 + 0.12) - 2)
            assert abs(vd.sum() - float(orig["vdw"])) < 1e-6
            count_h = rec_h[:, None].astype(int) + lig_h
            row = {
                "target": q["target"],
                "query": query,
                "receiver": receiver,
                "scorer": arm,
                "id": uid,
                "rmsd": orig["rmsd"],
            }
            for n in (0, 1, 2):
                mask = count_h == n
                row.update(
                    {f"vdw_{n}H": vd[mask].sum(), f"min_dist_{n}H": d[mask].min()}
                )
            for side, mask in (
                ("protein_H_ligand_heavy", rec_h[:, None] & ~lig_h),
                ("protein_heavy_ligand_H", ~rec_h[:, None] & lig_h),
            ):
                row[side + "_vdw"] = vd[mask].sum()
                row[side + "_min_A"] = d[mask].min()
            i, j = np.unravel_index(np.argmax(vd), vd.shape)
            ra = rec.GetAtomWithIdx(int(i))
            la = lig.GetAtomWithIdx(int(j))
            parent = ra.GetNeighbors()[0] if ra.GetAtomicNum() == 1 else ra
            parent_xyz = R[parent.GetIdx()]
            chains = (fx / receiver / "chain-A.pdb").read_text().splitlines()
            sites = [
                line
                for line in chains
                if line.startswith(("ATOM  ", "HETATM"))
                and np.linalg.norm(
                    [
                        float(line[ix : ix + 8]) - a
                        for a, ix in zip(parent_xyz, (30, 38, 46))
                    ]
                )
                < 0.0011
            ]
            assert len(sites) == 1
            row.update(
                max_pair_vdw=vd[i, j],
                max_pair_r_A=d[i, j],
                receptor_element=ra.GetSymbol(),
                receptor_heavy_parent=sites[0][12:27].strip(),
                ligand_element=la.GetSymbol(),
                ligand_heavy_parent_1based=1
                + (
                    la.GetNeighbors()[0].GetIdx()
                    if la.GetAtomicNum() == 1
                    else la.GetIdx()
                ),
            )
            rows.append(row)
    write(args.output / "contacts.csv", rows)
