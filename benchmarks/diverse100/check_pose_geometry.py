"""Post-freeze geometric screens on real poses, separate from primary endpoints and admission."""

import argparse
import csv
import gzip
import hashlib
import json
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

import numpy as np
from evaluate_poses import write
from rdkit import Chem


def atom_positions(lines):
    return {
        int(s[6:11]): tuple(float(s[i : i + 8]) for i in (30, 38, 46))
        for s in lines
        if s.startswith(("ATOM  ", "HETATM"))
    }


def oriented_volume(x, indices):
    # The order comes from the chemical graph and is invariant to overall rigid rotation.
    p = x[indices]
    return np.einsum(
        "ij,ij->i", p[:, 0] - p[:, 3], np.cross(p[:, 1] - p[:, 3], p[:, 2] - p[:, 3])
    )


@lru_cache(1024)
def ligand_model(path, digest):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError("Changed ligand input")
    lines = data.decode("ascii").splitlines()
    smiles = [
        r
        for r in lines
        if r.startswith("REMARK SMILES ") and not r.startswith("REMARK SMILES IDX ")
    ]
    indices = [
        int(v)
        for r in lines
        if r.startswith("REMARK SMILES IDX ")
        for v in r[17:].split()
    ]
    if len(smiles) != 1 or len(indices) % 2:
        return None, "unavailable SMILES/serial map"
    mol = Chem.MolFromSmiles(smiles[0].split(maxsplit=2)[2])
    if mol is None:
        return None, "unreadable mapped SMILES"
    index = dict(zip(indices[::2], indices[1::2]))
    if (
        len(indices) != 2 * mol.GetNumAtoms()
        or set(index) != set(range(1, mol.GetNumAtoms() + 1))
        or len(set(index.values())) != mol.GetNumAtoms()
    ):
        return None, "incomplete heavy-atom index map"
    serials = [index[i + 1] for i in range(mol.GetNumAtoms())]
    xyz = atom_positions(lines)
    if not set(serials) <= xyz.keys():
        return None, "index map missing from prepared coordinates"
    start = np.array([xyz[i] for i in serials])
    bonds = np.array(
        [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()], int
    ).reshape(-1, 2)
    if not len(bonds):
        return None, "no mapped covalent bonds"
    b0 = np.linalg.norm(start[bonds[:, 0]] - start[bonds[:, 1]], axis=1)
    distance = Chem.GetDistanceMatrix(mol)
    ii, jj = np.where(np.triu(distance >= 4, 1))
    table = Chem.GetPeriodicTable()
    radii = np.array([table.GetRvdw(a.GetAtomicNum()) for a in mol.GetAtoms()])
    sum_r = radii[ii] + radii[jj]
    tags = (Chem.ChiralType.CHI_TETRAHEDRAL_CCW, Chem.ChiralType.CHI_TETRAHEDRAL_CW)
    tetra = []
    for a in mol.GetAtoms():
        if a.GetChiralTag() not in tags:
            continue
        n = sorted(v.GetIdx() for v in a.GetNeighbors())
        if len(n) == 3:
            n.append(a.GetIdx())
        if len(n) == 4:
            tetra.append(n)
    tetra = np.array(tetra, int).reshape(-1, 4)
    vol = oriented_volume(start, tetra) if len(tetra) else np.array([])
    good = np.abs(vol) > 0.2
    return (serials, bonds, b0, ii, jj, sum_r, tetra[good], vol[good]), None


def mode_outcome(model, atoms):
    serials, bonds, b0, ii, jj, rvdw, tetra, vol = model
    x = np.array([atoms[s] for s in serials])
    length = np.linalg.norm(x[bonds[:, 0]] - x[bonds[:, 1]], axis=1)
    deviations = np.abs(length - b0)
    # The same fixed covalent graph supplies the unbound prepared reference.
    b = (deviations > 0.3) & (deviations > 0.2 * b0)
    overlap = np.linalg.norm(x[ii] - x[jj], axis=1) / rvdw
    v = oriented_volume(x, tetra) if len(tetra) else np.array([])
    flip = (v * vol < 0) & (np.abs(v) > 0.2)
    record = {
        "bond_distortion": bool(b.any()),
        "graph_distant_clash": bool((overlap < 0.55).any()),
        "stereo_inversion": bool(flip.any()),
        "has_distant_pairs": bool(len(ii)),
        "has_stereo": bool(len(vol)),
        "max_bond_delta_A": float(max(deviations)),
        "min_vdw_ratio": float(min(overlap)) if len(ii) else None,
        "n_inverted": int(flip.sum()),
    }
    if b.any() or flip.any() or record["graph_distant_clash"]:
        worst = int(np.argmax(deviations))
        i, j = bonds[worst]
        record.update(
            max_delta_bond_serials=f"{serials[i]}|{serials[j]}",
            max_delta_bond_input_A=float(b0[worst]),
            max_delta_bond_output_A=float(length[worst]),
        )
        if len(ii):
            pair = int(np.argmin(overlap))
            record["closest_vdw_pair_serials"] = (
                f"{serials[ii[pair]]}|{serials[jj[pair]]}"
            )
        record["inverted_tetrahedra"] = json.dumps(
            [
                {
                    "serials": [serials[j] for j in tetra[k]],
                    "input_determinant_A3": float(vol[k]),
                    "output_determinant_A3": float(v[k]),
                }
                for k in np.flatnonzero(flip)
            ],
            separators=(",", ":"),
        )
    return record


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("tasks", "data", "runs", "out"):
        p.add_argument(name, type=Path)
    a = p.parse_args()
    with a.tasks.open() as f:
        tasks = {r["task_id"]: r for r in csv.DictReader(f)}
    totals = defaultdict(Counter)
    detail = []
    missing = []
    for line in a.runs.read_text().splitlines():
        r = json.loads(line)
        t = tasks[r["task_id"]]
        key = (r["regime"], r["seed"], r["engine"])
        totals[key]["attempts"] += 1
        if r["status"] != "ok":
            continue
        counts = totals[key]
        counts["completed"] += 1
        model, reason = ligand_model(a.data / t["ligand"], r["ligand_sha256"])
        if reason is not None:
            counts["unmapped_runs"] += 1
            missing.append({"task_id": r["task_id"], "reason": reason})
            continue
        raw = (a.runs.parent / r["pose"]).read_bytes()
        if hashlib.sha256(raw).hexdigest() != r["pose_sha256"]:
            raise ValueError("Pose fingerprint mismatch")
        modes = [s for s in raw.decode("ascii").split("ENDMDL") if s.strip()]
        if len(modes) != r["published_n"]:
            raise ValueError("Incomplete published pool")
        for rank, block in enumerate(modes, 1):
            atoms = atom_positions(block.splitlines())
            if not set(model[0]) <= atoms.keys():
                counts["unmapped_modes"] += 1
                missing.append(
                    {
                        "task_id": r["task_id"],
                        "reason": "missing serial in published mode",
                    }
                )
                continue
            res = mode_outcome(model, atoms)
            flags = ("bond_distortion", "graph_distant_clash", "stereo_inversion")
            any_flag = any(res[k] for k in flags)
            for scope in ("mode", "top1") if rank == 1 else ("mode",):
                counts[scope + "_evaluable"] += 1
                counts[scope + "_distant_pair_eligible"] += res["has_distant_pairs"]
                counts[scope + "_stereo_eligible"] += res["has_stereo"]
                counts[scope + "_any_flag"] += any_flag
                for k in flags:
                    counts[scope + "_" + k] += res[k]
            if any_flag:
                detail.append(
                    dict(
                        task_id=r["task_id"],
                        target=t["target"],
                        regime=key[0],
                        seed=key[1],
                        engine=key[2],
                        rank=rank,
                        **res,
                    )
                )
    a.out.mkdir(parents=True, exist_ok=True)
    result = []
    for (regime, seed, engine), c in sorted(totals.items()):
        row = dict(
            regime=regime,
            seed=seed,
            engine=engine,
            **{
                m: c[m]
                for m in ("attempts", "completed", "unmapped_runs", "unmapped_modes")
            },
        )
        for scope in ("top1", "mode"):
            for m in (
                "evaluable",
                "distant_pair_eligible",
                "stereo_eligible",
                "any_flag",
                "bond_distortion",
                "graph_distant_clash",
                "stereo_inversion",
            ):
                row[scope + "_" + m] = c[scope + "_" + m]
            n = c[scope + "_evaluable"]
            row[scope + "_any_flag_fraction"] = (
                c[scope + "_any_flag"] / n if n else None
            )
        result.append(row)
    write(a.out / "posthoc_geometry.csv", result)
    write(
        a.out / "unevaluable.csv",
        [
            {"task_id": t, "reason": s}
            for t, s in sorted({(r["task_id"], r["reason"]) for r in missing})
        ],
        ["task_id", "reason"],
    )
    path = a.out / "flagged_poses.csv"
    write(
        path,
        detail,
        [
            "task_id",
            "target",
            "regime",
            "seed",
            "engine",
            "rank",
            "bond_distortion",
            "graph_distant_clash",
            "stereo_inversion",
            "has_distant_pairs",
            "has_stereo",
            "max_bond_delta_A",
            "min_vdw_ratio",
            "n_inverted",
        ],
    )
    (a.out / "flagged_poses.csv.gz").write_bytes(
        gzip.compress(path.read_bytes(), compresslevel=6, mtime=0)
    )
    path.unlink()
    print(
        len(detail), "flagged published modes;", len(missing), "unmapped observations"
    )


if __name__ == "__main__":
    main()
