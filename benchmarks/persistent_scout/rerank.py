"""Freeze native coordinates and rescore the complete five default pools on the stable graph."""

import argparse
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
import sys
import tarfile
from tempfile import TemporaryDirectory
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
sys.path.insert(0, str(BENCH / "round_evaluation"))
import keap1_rerank as common
from run_panel import panel

OUT = HERE / "default_rerank"
ROLES = ("official", "parent", "stable", "de", "blind", "renewal", "scout", "detached")
FOUR = BENCH / "geometry_comparison/upstream/four_versions"


def calculate(work, output, probe):
    sources = [
        ("official", FOUR / "results", "official"),
        ("official", FOUR / "default_completion", "official"),
        ("parent", FOUR / "results", "parent"),
        ("stable", BENCH / "gate_cost/fixed", "stable"),
        ("de", BENCH / "search_reconstruction_round/fixed", "candidate"),
        ("blind", BENCH / "exploration_allocation/blind/default", "candidate"),
        ("renewal", BENCH / "round_evaluation/fixed", "candidate"),
        ("scout", HERE / "scout/fixed", "candidate"),
        ("detached", HERE / "detached/fixed", "candidate"),
    ]
    groups = defaultdict(list)
    for role, folder, original in sources:
        table = {
            (r["key"], int(r["rank"])): r for r in common.read(folder / "ranks.csv")
        }
        with tarfile.open(folder / "raw.tar.xz") as tar:
            for cell in common.read(folder / "cells.csv"):
                if (
                    cell["arm"] != original
                    or cell["cohort"] != "default"
                    or cell["status"] != "ok"
                ):
                    continue
                key = cell["key"]
                raw = tar.extractfile(key + ".pdbqt").read()
                assert sha256(raw).hexdigest() == cell["pool_sha256"]
                k = (cell["query"], cell["receiver"], cell["seed"])
                for rank, block in enumerate(raw.split(b"ENDMDL")[:-1], 1):
                    lines = block.strip().splitlines()
                    assert lines[0].decode().split() == ["MODEL", str(rank)]
                    name = "-".join((*k, role, str(rank))) + ".pdbqt"
                    pose = work / name
                    pose.write_bytes(b"\n".join(lines[1:]) + b"\n")
                    metrics = table[key, rank]
                    groups[k].append(
                        dict(
                            query=k[0],
                            receiver=k[1],
                            seed=k[2],
                            source=role,
                            rank=rank,
                            rmsd=float(metrics["rmsd"]),
                            native_score=float(metrics["score"]),
                            file=name,
                            pose_sha256=common.digest(pose),
                            pool_sha256=cell["pool_sha256"],
                        )
                    )
    assert len(groups) == 5
    frozen = {
        (q["pdb"], r["pdb"], str(seed)): (f, r["center"])
        for kind, f, q, r, _, seed, _ in panel(work / "fixtures")
        if kind == "default"
    }
    raw = work / "logs"
    raw.mkdir()
    output.mkdir(parents=True, exist_ok=True)
    if not probe:
        with tarfile.open(OUT / "raw.tar.xz") as tar:
            tar.extractall(raw, filter="data")
    poses, winners, costs = [], [], []
    for (q, r, seed), models in sorted(groups.items()):
        assert tuple(dict.fromkeys(x["source"] for x in models)) == ROLES
        name = "-".join((q, r, seed))
        log = raw / (name + ".log")
        if probe:
            fixtures, center = frozen[q, r, seed]
            cmd = [
                str(probe),
                str(fixtures / r / "receptor.pdbqt"),
                str(fixtures / q / "ligand.pdbqt"),
                *map(str, center),
                *(str(work / m["file"]) for m in models),
            ]
            (raw / (name + ".argv.json")).write_text(json.dumps(cmd, indent=2) + "\n")
            cost = common.execute(cmd, log, 180)
            assert cost["exit"] in (0, 1) and cost["status"] in ("ok", "failed")
            costs.append(
                dict(
                    query=q,
                    receiver=r,
                    seed=seed,
                    probe_sha256=common.digest(probe),
                    **cost,
                )
            )
        scored = common.scores(log.read_text(), models)
        poses.extend(scored)
        with patch.object(common, "ROLES", ROLES):
            winners.extend(common.winners(scored))
    common.csvfile(output / "poses.csv", poses)
    common.csvfile(output / "cells.csv", winners)
    if probe:
        common.csvfile(output / "costs.csv", costs)
        with tarfile.open(output / "raw.tar.xz", "w:xz") as tar:
            for f in sorted(raw.iterdir()):
                tar.add(f, arcname=f.name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("probe", nargs="?", type=lambda s: Path(s).resolve())
    args = parser.parse_args()
    with TemporaryDirectory() as d:
        work = Path(d)
        out = OUT if args.probe else work / "reconstructed"
        calculate(work, out, args.probe)
        if not args.probe:
            for p in out.iterdir():
                assert p.read_bytes() == (OUT / p.name).read_bytes(), p.name
