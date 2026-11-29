"""Score all published reciprocal CRBN poses on the same prepared ligand graph."""

import argparse
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
import sys
import tarfile
import tempfile

from panel import ARMS, BENCH, HERE

sys.path.insert(0, str(BENCH / "round_evaluation"))
import keap1_rerank as common


def calculate(fixtures, work, out, probe):
    out.mkdir(exist_ok=True)
    raw = work / "raw"
    raw.mkdir()
    if not probe:
        with tarfile.open(HERE / "rerank/raw.tar.xz") as t:
            t.extractall(raw, filter="data")
    results = HERE / "topology"
    rmsd = {(r["key"], int(r["rank"])): r for r in common.read(results / "ranks.csv")}
    roles = {arm: i for i, arm in enumerate(ARMS)}
    groups = defaultdict(list)
    with tarfile.open(results / "raw.tar.xz") as arc:
        cells = sorted(
            common.read(results / "cells.csv"), key=lambda r: roles[r["arm"]]
        )
        for cell in cells:
            if cell["cohort"] != "reciprocal":
                continue
            pool = arc.extractfile(cell["key"] + ".pdbqt").read()
            assert sha256(pool).hexdigest() == cell["pool_sha256"]
            group = cell["query"], cell["receiver"], cell["seed"]
            for rank, model in enumerate(pool.split(b"ENDMDL")[:-1], 1):
                lines = model.strip().splitlines()
                assert lines[0].split() == [b"MODEL", str(rank).encode()]
                block = b"\n".join(lines[1:]) + b"\n"
                path = work / (cell["key"] + f"-{rank}.pdbqt")
                path.write_bytes(block)
                xyz = b"\n".join(
                    l[:54] for l in lines if l.startswith((b"ATOM", b"HETATM"))
                )
                r = rmsd[cell["key"], rank]
                groups[group].append(
                    dict(
                        query=group[0],
                        receiver=group[1],
                        seed=group[2],
                        source=cell["arm"],
                        rank=rank,
                        rmsd=float(r["rmsd"]),
                        native_score=float(r["score"]),
                        file=path.name,
                        pose_sha256=common.digest(path),
                        coordinate_sha256=sha256(xyz).hexdigest(),
                    )
                )
    allrows, winners, costs = [], [], []
    common.ROLES = ARMS
    for (q, r, s), rows in sorted(groups.items()):
        stem = "-".join((q, r, s))
        if probe:
            center = json.loads((fixtures / r / "metadata.json").read_text())["center"]
            cmd = [
                str(probe),
                str(fixtures / r / "receptor.pdbqt"),
                str(fixtures / q / "ligand.pdbqt"),
                *map(str, center),
                *(str(work / v["file"]) for v in rows),
            ]
            (raw / (stem + ".argv.json")).write_text(json.dumps(cmd) + "\n")
            cost = common.execute(cmd, raw / (stem + ".log"), 180)
            assert cost["exit"] in (0, 1)
            costs.append(
                dict(
                    query=q,
                    receiver=r,
                    seed=s,
                    probe_sha256=common.digest(probe),
                    **cost,
                )
            )
        values = common.scores((raw / (stem + ".log")).read_text(), rows)
        allrows.extend(values)
        for row in common.winners(values):
            src = [v for v in values if row["source"] in ("union", v["source"])]
            eligible = [v for v in src if v["fixed_value"] is not None]
            choice = min(eligible, key=lambda v: v["fixed_value"]) if eligible else {}
            row.update(
                unique_coordinate_sets=len({v["coordinate_sha256"] for v in src}),
                restricted_winner_rmsd_A=choice.get("rmsd"),
                restricted_winner_source=choice.get("source"),
            )
            winners.append(row)
    common.csvfile(out / "poses.csv", allrows)
    common.csvfile(out / "cells.csv", winners)
    if probe:
        common.csvfile(out / "costs.csv", costs)
        with tarfile.open(out / "raw.tar.xz", "w:xz") as t:
            for file in sorted(raw.iterdir()):
                t.add(file, arcname=file.name)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("fixtures", type=Path)
    p.add_argument("--probe", type=lambda arg: Path(arg).resolve())
    a = p.parse_args()
    with tempfile.TemporaryDirectory() as d:
        work = Path(d)
        out = HERE / "rerank" if a.probe else work / "out"
        calculate(a.fixtures.resolve(), work, out, a.probe)
        if not a.probe:
            assert all(
                f.read_bytes() == (HERE / "rerank" / f.name).read_bytes()
                for f in out.iterdir()
            )
