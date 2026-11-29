"""Rebuild native pools, all-atom coordinates and full MMFF rankings."""

import argparse
import importlib.util
import resource
import tarfile
import time
from pathlib import Path

import meeko
import numpy as np
from rdkit import Chem, rdBase
from scipy.spatial import cKDTree
from score import direct_check, ligand, parameters, receptor, score

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
PRIOR = BENCH / "receptor_pair_audit"
spec = importlib.util.spec_from_file_location("crossover", PRIOR / "run.py")
history = importlib.util.module_from_spec(spec)
spec.loader.exec_module(history)
from common import blocks, coordinate_id, digest, read, save, write
from structure import coordinates, replay


def pools(work, candidate_dir):
    fx, union = history.restore(work)
    old = read(PRIOR / "results/scores.csv")
    natives = {
        (r["query"], r["receiver"], r["id"]): float(r["fixed"])
        for r in old
        if r["arm"] == "native" and r["field"] == "receiver" and r["status"] == "POSE"
    }
    common = {
        (r["query"], r["receiver"], r["id"])
        for r in old
        if r["arm"] == "native" and r["field"] == "cognate" and r["status"] == "POSE"
    } & natives.keys()
    stable_dir = BENCH / "fork_structure/fixed/fixed"
    stable = {
        (r["query"], r["receiver"]): r
        for r in read(stable_dir / "cells.csv")
        if (r["cohort"], r["seed"], r["arm"]) == ("reciprocal", "85231", "candidate")
    }
    with tarfile.open(stable_dir / "raw.tar.xz") as tar:
        for q, r, ref in replay.experiments("reciprocal", fx):
            group = q["pdb"], r["pdb"]
            active = {
                uid: b for uid, b in union[group].items() if (*group, uid) in common
            }
            jobs = [("historical", uid, natives[*group, uid]) for uid in sorted(active)]
            cell = stable[group]
            published = tar.extractfile(cell["key"] + ".pdbqt").read()
            assert digest(published) == cell["pool_sha256"]
            name = f"reciprocal-{group[0]}-{group[1]}-85231-candidate.pdbqt"
            new = (candidate_dir / name).read_bytes()
            hashes = {"stable_pool": digest(published), "candidate_pool": digest(new)}
            for source, payload in (("stable", published), ("candidate", new)):
                for rank, b in enumerate(blocks(payload.decode()), 1):
                    uid = coordinate_id(b)
                    active.setdefault(uid, b)
                    jobs.append((source, uid, rank))
            yield fx, q, r, ref, active, jobs, hashes


def inspect_receptor(mol, pdbqt):
    native = coordinates(pdbqt.read_text())
    pdbqt_atoms = [
        l for l in pdbqt.read_text().splitlines() if l.startswith(("ATOM  ", "HETATM"))
    ]
    heavy = np.array(
        [native[int(l[6:11])] for l in pdbqt_atoms if l.split()[-1] not in ("HD", "H")]
    )
    mol_heavy = mol.GetConformer().GetPositions()[
        [a.GetAtomicNum() != 1 for a in mol.GetAtoms()]
    ]
    # The independent chain input and the ready-to-dock receptor must have identical heavy coordinates.
    assert (
        len(heavy) == len(mol_heavy)
        and np.max(cKDTree(heavy).query(mol_heavy)[0]) < 0.0011
    )


def evaluate(args):
    output = args.output
    output.mkdir(exist_ok=True, parents=True)
    args.work.mkdir(exist_ok=False, parents=True)
    started = time.perf_counter(), time.process_time()
    rows, checks, receipts = [], [], []
    xyz = {}
    for fx, q, r, ref, active, jobs, hashes in pools(args.work, args.candidate_dir):
        target, query, receiver = q["target"], q["pdb"], r["pdb"]
        stamp = time.perf_counter(), time.process_time()
        print(query, receiver, flush=True)
        rec_path = fx / receiver / "chain-A.pdb"
        prot = receptor(rec_path)
        inspect_receptor(prot, fx / receiver / "receptor.pdbqt")
        rec_xyz = prot.GetConformer().GetPositions()
        xyz[receiver] = rec_xyz
        # Lexicographic first ID on the primary library, independent of native rank or accuracy.
        first = min(uid for src, uid, _ in jobs if src == "historical")
        table, cache = None, {}
        for uid in [first] if args.direct else sorted(active):
            b = active[uid]
            mol, n = ligand(b)
            heavy = mol.GetConformer().GetPositions()[
                [a.GetAtomicNum() != 1 for a in mol.GetAtoms()]
            ]
            pose = coordinates(b)
            # Same atom-index map and stereochemical graph were used for each pose.
            expected_atoms = np.array([pose[i] for i in q["serial"]])
            assert len(heavy) == len(expected_atoms)
            assert np.max(abs(heavy - expected_atoms)) < 2e-5
            assert Chem.MolToSmiles(Chem.RemoveHs(mol)) == q["canonical_smiles"]
            if table is None:
                table = parameters(prot, mol)
            calculated = score(rec_xyz, mol, table)
            rmsd = np.sqrt(
                np.square(expected_atoms - ref).sum(axis=2).mean(axis=1)
            ).min()
            cache[uid] = dict(
                target=target,
                query=query,
                receiver=receiver,
                id=uid,
                rmsd=rmsd,
                ligand_charge=Chem.GetFormalCharge(mol),
                h_E=n,
                h_G=n,
                pose_sha256=digest(b.encode()),
                **calculated,
            )
            xyz[query + "_" + receiver + "_" + uid] = mol.GetConformer().GetPositions()
            if args.direct:
                checks.append(
                    dict(
                        query=query,
                        receiver=receiver,
                        id=uid,
                        **direct_check(prot, mol, calculated),
                    )
                )
        if not args.direct:
            rows.extend(
                dict(source=s, native=orig, **cache[uid]) for s, uid, orig in jobs
            )
        receipts.append(
            dict(
                query=query,
                receiver=receiver,
                chain_sha256=digest(rec_path.read_bytes()),
                receptor_charge=Chem.GetFormalCharge(prot),
                receptor_atoms=prot.GetNumAtoms(),
                ligand_atoms=mol.GetNumAtoms(),
                unique_evaluations=len(cache),
                cpu_s=time.process_time() - stamp[1],
                wall_s=time.perf_counter() - stamp[0],
                peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                **hashes,
            )
        )
        if args.direct:
            write(output / "direct.csv", checks)
    if not args.direct:
        assert sum(r["source"] == "historical" for r in rows) == 541
        write(output / "poses.csv", rows)
        np.savez_compressed(output / "coordinates.npz", **xyz)
    save(
        output / ("direct_receipt.json" if args.direct else "receipt.json"),
        {
            "cells": receipts,
            "wall_s": time.perf_counter() - started[0],
            "cpu_s": time.process_time() - started[1],
            "rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            "rdkit": rdBase.rdkitVersion,
            "meeko": meeko.__version__,
        },
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("candidate_dir", type=Path)
    p.add_argument("work", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--direct", action="store_true")
    evaluate(p.parse_args())
