"""Rebuild each blind union from PDBQT archives; compare explicit dry scorers on the same coordinates."""

import argparse
from collections import defaultdict
import json
from pathlib import Path
import sys
import tarfile

import numpy as np
from scipy.stats import spearmanr

from common import (
    BENCH,
    ROOT,
    SCORERS,
    atom_lines,
    blocks,
    coordinate_id,
    digest,
    read,
    rescore,
    timed,
    write,
)

FOUR = BENCH / "geometry_comparison/upstream/four_versions"
sys.path.insert(0, str(FOUR.parent))
import replay

ARCHIVES = [
    (
        FOUR / "results",
        {"official": "8eb4040", "parent": "05ec6ed", "candidate": "5847b1b"},
    ),
    (FOUR / "bfgs_results", {"e7031e9": "e7031e9", "2326430": "2326430"}),
    (BENCH / "fork_structure/fixed/fixed", {"candidate": "1c672a8"}),
]


def coordinates(model):
    return {
        int(l[6:11]): np.array([float(l[i : i + 8]) for i in (30, 38, 46)])
        for l in atom_lines(model)
    }


def transferred(ligand, query, ref):
    original = ligand.read_text()
    xyz = coordinates(original)
    heavy = dict(zip(query["serial"], ref[0], strict=True))
    result = []
    for line in original.splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            index = int(line[6:11])
            if index in heavy:
                v = heavy[index]
            else:
                assert line.split()[-1] in ("H", "HD")
                parent = min(heavy, key=lambda i: np.linalg.norm(xyz[i] - xyz[index]))
                displacement = xyz[index] - xyz[parent]
                assert np.linalg.norm(displacement) < 1.3
                v = heavy[parent] + displacement
            line = line[:30] + "".join(f"{n:8.3f}" for n in v) + line[54:]
        result.append(line)
    return "\n".join(result) + "\n"


def rank_summary(rows, scorer):
    complete = [
        r
        for r in rows
        if r["role"] == "blind" and all(r.get(s + "_status") == "POSE" for s in SCORERS)
    ]
    refs = [r for r in rows if r["role"] == "reference"]
    assert len(refs) == 1
    ref = refs[0]
    s = scorer + "_fixed"
    near = [r[s] for r in complete if r["rmsd"] <= 2]
    far = [r[s] for r in complete if r["rmsd"] > 5]
    best = min(complete, key=lambda r: (r[s], r["id"])) if complete else None
    oracle = min((r["rmsd"] for r in complete), default=None)
    return dict(
        scorer=scorer,
        blind_total=len(rows) - 1,
        single_scorable=sum(
            r["role"] == "blind" and r[scorer + "_status"] == "POSE" for r in rows
        ),
        blind_common=len(complete),
        near_n=len(near),
        far_n=len(far),
        top_A=best["rmsd"] if best else None,
        top_id=best["id"] if best else None,
        oracle_A=oracle,
        regret_A=best["rmsd"] - oracle if best else None,
        rho=float(
            spearmanr([r[s] for r in complete], [r["rmsd"] for r in complete]).statistic
        )
        if len(complete) > 1
        else None,
        best_near_minus_best_far=min(near) - min(far) if near and far else None,
        ref_minus_best_far=ref[s] - min(far) if far and s in ref else None,
        ref_rank_lower_is_better=1 + sum(r[s] < ref[s] for r in complete)
        if s in ref
        else None,
    )


def run(work, out, probe, candidate):
    fx = work / "fixtures"
    manifest = json.loads((FOUR / "inputs.json").read_text())
    archive = ROOT / manifest["archive"]
    assert digest(archive.read_bytes()) == manifest["sha256"]
    with tarfile.open(archive) as t:
        t.extractall(fx, filter="data")
    for name, files in manifest["inputs"].items():
        for file, expected in files.items():
            assert digest((fx / name / file).read_bytes()) == expected
    experiments = {
        (q["pdb"], r["pdb"]): (q, r, ref)
        for q, r, ref in replay.experiments("reciprocal", fx)
    }
    models = defaultdict(dict)
    source_rows = []
    archives = ARCHIVES + ([(candidate, {"candidate": "66e6169"})] if candidate else [])
    for path, roles in archives:
        cells = [
            r
            for r in read(path / "cells.csv")
            if r["arm"] in roles and r["cohort"] == "reciprocal"
        ]
        ranks = {
            (r["key"], int(r["rank"])): float(r["rmsd"])
            for r in read(path / "ranks.csv")
        }
        assert len(cells) == 20 * len(roles)
        with tarfile.open(path / "raw.tar.xz") as pool:
            for cell in cells:
                name = cell["key"] + ".pdbqt"
                data = pool.extractfile(name).read()
                assert digest(data) == cell["pool_sha256"]
                group = cell["query"], cell["receiver"]
                q, r, ref = experiments[group]
                for i, model in enumerate(blocks(data.decode()), 1):
                    uid = coordinate_id(model)
                    xyz = coordinates(model)
                    dx = np.array([xyz[j] for j in q["serial"]]) - ref
                    error = np.sqrt(np.square(dx).sum(axis=2).mean(axis=1)).min()
                    assert abs(error - ranks[cell["key"], i]) < 1e-10
                    models[group][uid] = (model, float(error), "blind")
                    source_rows.append(
                        dict(
                            query=group[0],
                            receptor=group[1],
                            source=roles[cell["arm"]],
                            seed=cell["seed"],
                            rank=i,
                            id=uid,
                            pool_sha256=digest(data),
                            block_sha256=digest(model.encode()),
                        )
                    )
    mode_rows, direction_rows, receipts = [], [], []
    for group, (q, r, ref) in sorted(experiments.items()):
        query, receiver = group
        ligand, receptor = fx / query / "ligand.pdbqt", fx / receiver / "receptor.pdbqt"
        # Each block uses the same frozen input graph irrespective of its search source.
        control = transferred(ligand, q, ref)
        control_id = coordinate_id(control)
        assert control_id not in models[group]
        c = coordinates(control)
        dr = np.array([c[j] for j in q["serial"]]) - ref
        error = np.sqrt(np.square(dr).sum(axis=2).mean(axis=1)).min()
        assert error < 0.00087
        models[group][control_id] = (control, float(error), "reference")
        direction = f"{query}-{receiver}"
        values, jobs = rescore(
            work / "scores" / direction,
            probe,
            direction,
            receptor,
            ligand,
            r["center"],
            [24] * 3,
            {uid: item[0] for uid, item in models[group].items()},
        )
        info = dict(target=q["target"], query=query, receptor=receiver)
        entries = [
            dict(**info, role=models[group][uid][2], rmsd=models[group][uid][1], **vals)
            for uid, vals in sorted(values.items())
        ]
        mode_rows.extend(entries)
        direction_rows.extend(dict(**info, **rank_summary(entries, s)) for s in SCORERS)
        receipts.extend(jobs)
    write(out / "sources.csv", source_rows)
    write(out / "coordinates.csv", mode_rows)
    write(out / "directions.csv", direction_rows)
    return receipts


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("probe", "work", "out"):
        p.add_argument(name, type=Path)
    p.add_argument(
        "--candidate", type=Path, help="additional research candidate archive directory"
    )
    a = p.parse_args()
    w, o, b = a.work.resolve(), a.out.resolve(), a.probe.resolve(strict=True)
    timed(lambda: run(w, o, b, a.candidate), w, o)
