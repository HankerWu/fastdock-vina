"""Rebuild the frozen library and evaluate a two-receptor crossover with native Vina."""

import argparse
import collections
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import tarfile
import time

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "score_transfer_audit"))
from common import ROOT, atom_lines, blocks, coordinate_id, digest, read, save, write
from structure import ARCHIVES, FOUR, coordinates, replay, transferred

ARMS = ("native", "gauss1", "gauss2", "repulsion", "hydrophobic", "hydrogen")
TERMS = ("fixed", "self", "inter", "intra")
ORIGINAL = HERE.parent / "score_transfer_audit/results/structure"


def restore(work):
    manifest = json.loads((FOUR / "inputs.json").read_text())
    archive = ROOT / manifest["archive"]
    assert digest(archive.read_bytes()) == manifest["sha256"]
    fixtures = work / "fixtures"
    with tarfile.open(archive) as packed:
        packed.extractall(fixtures, filter="data")
    for pdb, files in manifest["inputs"].items():
        for file, sha in files.items():
            assert digest((fixtures / pdb / file).read_bytes()) == sha
    poses = collections.defaultdict(dict)
    sources = read(ORIGINAL / "sources.csv")
    source_index = {
        (r["source"], r["query"], r["receptor"], r["seed"], int(r["rank"])): r
        for r in sources
    }
    count = 0
    for directory, arms in ARCHIVES:
        with tarfile.open(directory / "raw.tar.xz") as tar:
            for cell in read(directory / "cells.csv"):
                if cell["arm"] not in arms or cell["cohort"] != "reciprocal":
                    continue
                payload = tar.extractfile(cell["key"] + ".pdbqt").read()
                assert digest(payload) == cell["pool_sha256"]
                group = cell["query"], cell["receiver"]
                for index, block in enumerate(blocks(payload.decode()), 1):
                    key = (arms[cell["arm"]], *group, cell["seed"], index)
                    record = source_index[key]
                    uid = coordinate_id(block)
                    assert record["id"] == uid and record["block_sha256"] == digest(
                        block.encode()
                    )
                    poses[group][uid] = block
                    count += 1
    assert count == len(sources) and sum(map(len, poses.values())) == 640
    return fixtures, poses


def inverse_map(query, receptor):
    keys = sorted(query["ca"].keys() & receptor["ca"].keys())
    keys = [
        k
        for k in keys
        if all(
            np.linalg.norm(np.array(e["ca"][k]) - e["center"]) < 14
            for e in (query, receptor)
        )
    ]
    assert len(keys) >= 12
    a, b = [np.array([e["ca"][k] for k in keys]) for e in (receptor, query)]
    u, _, vt = np.linalg.svd((a - a.mean(0)).T @ (b - b.mean(0)))
    sign = np.sign(np.linalg.det(u @ vt))
    rot = u @ np.diag([1.0, 1.0, sign]) @ vt
    assert abs(np.linalg.det(rot) - 1) < 1e-8
    return lambda xyz: (xyz - a.mean(0)) @ rot + b.mean(0)


def transform(block, apply):
    lines = []
    for line in block.splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            xyz = [float(line[i : i + 8]) for i in (30, 38, 46)]
            line = line[:30] + "".join(f"{v:8.3f}" for v in apply(xyz)) + line[54:]
        lines.append(line)
    return "\n".join(lines) + "\n"


def prepare(work):
    fx, poses = restore(work)
    old = {
        (r["query"], r["receptor"], r["id"]): r
        for r in read(ORIGINAL / "coordinates.csv")
    }
    groups, manifest = [], []
    for q, r, reference in replay.experiments("reciprocal", fx):
        group = q["pdb"], r["pdb"]
        ligand = fx / q["pdb"] / "ligand.pdbqt"
        blind = poses[group]
        control = transferred(ligand, q, reference)
        control_id = coordinate_id(control)
        assert control_id not in blind
        control_cognate = transferred(ligand, q, np.asarray(q["mapped"]))
        back = inverse_map(q, r)
        for field, rec in (("receiver", r), ("cognate", q)):
            directory = work / "coordinates" / "-".join(group) / field
            directory.mkdir(parents=True)
            files = []
            for uid, block in sorted({**blind, control_id: control}.items()):
                row = old[*group, uid]
                if field == "cognate":
                    block = (
                        control_cognate if uid == control_id else transform(block, back)
                    )
                path = directory / (uid + ".pdbqt")
                path.write_text(block)
                files.append(path)
                coords = coordinates(block)
                xyz = np.array([coords[i] for i in q["serial"]])
                ref = np.asarray(q["mapped"]) if field == "cognate" else reference
                error = np.sqrt(np.square(xyz - ref).sum(axis=2).mean(axis=1)).min()
                assert abs(error - float(row["rmsd"])) < 0.00087
                excess = np.max(abs(xyz - np.array(rec["center"])) - 12)
                manifest.append(
                    dict(
                        target=q["target"],
                        query=group[0],
                        receiver=group[1],
                        field=field,
                        id=uid,
                        field_id=coordinate_id(block),
                        pdbqt_sha256=digest(block.encode()),
                        role=row["role"],
                        rmsd=float(row["rmsd"]),
                        field_rmsd=error,
                        max_axis_excess_A=excess,
                    )
                )
            groups.append(
                (
                    group,
                    field,
                    fx / rec["pdb"] / "receptor.pdbqt",
                    ligand,
                    rec["center"],
                    files,
                )
            )
    return old, groups, manifest


def execute(cmd, log):
    t = time.perf_counter()
    with log.open("wb") as f:
        proc = subprocess.Popen(cmd, stdout=f, stderr=subprocess.STDOUT)
        _, stat, usage = os.wait4(proc.pid, 0)
        proc.returncode = os.waitstatus_to_exitcode(stat)
    if proc.returncode:
        raise RuntimeError(log.read_text()[-2000:])
    return dict(
        cpu_s=usage.ru_utime + usage.ru_stime,
        wall_s=time.perf_counter() - t,
        peak_rss_kib=usage.ru_maxrss,
        stdout_sha256=digest(log.read_bytes()),
    )


def main(probe, work, out):
    start, cpu = time.perf_counter(), time.process_time()
    work.mkdir(parents=True, exist_ok=False)
    out.mkdir(parents=True, exist_ok=True)
    old, groups, manifest = prepare(work)
    prepared = dict(wall_s=time.perf_counter() - start, cpu_s=time.process_time() - cpu)
    geo = {(r["query"], r["receiver"], r["field"], r["id"]): r for r in manifest}
    write(out / "inputs.csv", manifest)
    launches, rows = [], []
    for group, field, receptor, ligand, center, files in groups:
        directory = work / "logs" / "-".join(group) / field
        directory.mkdir(parents=True)
        for i, arm in enumerate(ARMS):
            ordered = files[:: 1 if i % 2 == 0 else -1]
            ids = [p.stem for p in ordered]
            log = directory / (arm + ".log")
            cost = execute(
                [
                    str(probe),
                    str(i - 1),
                    str(receptor),
                    str(ligand),
                    *map(str, center),
                    *map(str, ordered),
                ],
                log,
            )
            launches.append(
                dict(
                    query=group[0],
                    receiver=group[1],
                    field=field,
                    arm=arm,
                    order=ids,
                    ligand_sha256=digest(ligand.read_bytes()),
                    receptor_sha256=digest(receptor.read_bytes()),
                    center=center,
                    **cost,
                )
            )
            seen = set()
            for line in log.read_text().splitlines():
                if not line.startswith(("POSE ", "FAILED ")):
                    continue
                status, idx, *values = line.split()
                uid = ids[int(idx)]
                assert uid not in seen
                seen.add(uid)
                meta = geo[*group, field, uid]
                assert (status == "POSE") == (meta["max_axis_excess_A"] <= 0.0001)
                row = dict(
                    query=group[0],
                    receiver=group[1],
                    field=field,
                    arm=arm,
                    id=uid,
                    status=status,
                )
                if status == "POSE":
                    row.update(zip(TERMS, map(float, values), strict=True))
                if field == "receiver" and arm == "native":
                    prior = old[*group, uid]
                    assert prior["vina_status"] == status
                    if status == "POSE":
                        assert all(
                            abs(row[k] - float(prior["vina_" + k])) < 1e-10
                            for k in TERMS
                        )
                rows.append(row)
            assert seen == set(ids)
    write(out / "scores.csv", rows)
    with tarfile.open(out / "raw.tar.xz", "w:xz") as archive:
        for directory in ("coordinates", "logs"):
            archive.add(work / directory, arcname=directory)
    save(
        out / "receipts.json",
        dict(
            probe_sha256=digest(probe.read_bytes()),
            launches=launches,
            preparation=prepared,
            native_score_calls=2 * sum(r["status"] == "POSE" for r in rows),
            gradient_calls=0,
            queries=len(rows),
            archive="fixed zero and native automatic reference for each pose in domain",
            parent_cpu_s=time.process_time() - cpu,
            wall_s=time.perf_counter() - start,
            parent_peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        ),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("probe", "work", "out"):
        p.add_argument(arg, type=lambda s: Path(s).resolve())
    main(**vars(p.parse_args()))
