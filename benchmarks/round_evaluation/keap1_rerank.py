"""Select on each frozen pool and the source union using one graph, map and unbound reference."""

import argparse
import json
import sys
import tarfile
import tempfile
from collections import defaultdict
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
sys.path.insert(0, str(BENCH / "geometry_comparison/upstream/four_versions"))
from evaluate import read
from run_panel import csvfile, digest, execute

OUT = HERE / "keap1_rerank"
ROLES = ("official", "parent", "stable", "differential", "blind", "candidate")


def load(work):
    groups = defaultdict(list)
    for arm in ROLES:
        if arm in ROLES[:4]:
            folder = BENCH / "landscape_reconstruction/KEAP1"
            original = "candidate" if arm == "differential" else arm
        else:
            folder = (
                BENCH
                / "exploration_allocation"
                / ("blind" if arm == "blind" else "allocation")
                / "KEAP1"
            )
            original = "candidate"
        modes = {(r["key"], int(r["rank"])): r for r in read(folder / "ranks.csv")}
        with tarfile.open(folder / "raw.tar.xz") as arc:
            for c in read(folder / "cells.csv"):
                if c["arm"] != original or c["cohort"] != "reciprocal":
                    continue
                pair = (c["query"], c["receiver"], c["seed"])
                key = c["key"]
                assert c["status"] == "ok"
                raw = arc.extractfile(key + ".pdbqt").read()
                assert sha256(raw).hexdigest() == c["pool_sha256"]
                blocks = [
                    b.strip().splitlines() for b in raw.split(b"ENDMDL") if b.strip()
                ]
                assert len(blocks) == int(c["modes"])
                for rank, lines in enumerate(blocks, 1):
                    assert lines[0].decode().split() == ["MODEL", str(rank)]
                    target = work / ("-".join((*pair, arm, str(rank))) + ".pdbqt")
                    target.write_bytes(b"\n".join(lines[1:]) + b"\n")
                    m = modes[key, rank]
                    groups[pair].append(
                        {
                            "query": pair[0],
                            "receiver": pair[1],
                            "seed": pair[2],
                            "source": arm,
                            "rank": rank,
                            "rmsd": float(m["rmsd"]),
                            "native_score": float(m["score"]),
                            "file": target.name,
                            "pose_sha256": digest(target),
                            "pool_sha256": c["pool_sha256"],
                        }
                    )
    assert len(groups) == 8
    return groups


def scores(log, rows):
    values = {}
    for line in log.splitlines():
        if line.startswith("POSE "):
            _, idx, energy, inter, intra = line.split()
            i = int(idx)
            assert i not in values and i in range(len(rows))
            values[i] = {
                "fixed_value": float(energy),
                "inter": float(inter),
                "intra": float(intra),
            }
    return [
        dict(r, **values.get(i, {"fixed_value": None, "inter": None, "intra": None}))
        for i, r in enumerate(rows)
    ]


def winners(rows):
    sums = []
    for arm in (*ROLES, "union"):
        pool = [r for r in rows if r["source"] == arm or arm == "union"]
        common = [r for r in pool if r["fixed_value"] is not None]
        oracle = min(r["rmsd"] for r in pool)
        minimum = min((r["fixed_value"] for r in common), default=None)
        tied = [r for r in common if r["fixed_value"] == minimum]
        chosen = tied[0] if tied and len(common) == len(pool) else None
        sums.append(
            {
                "query": pool[0]["query"],
                "receiver": pool[0]["receiver"],
                "seed": pool[0]["seed"],
                "source": arm,
                "scheduled": len(pool),
                "domain": len(common),
                "oracle": oracle,
                "native_top1": pool[0]["rmsd"] if arm != "union" else None,
                "common_top1": chosen["rmsd"] if chosen else None,
                "common_regret": chosen["rmsd"] - oracle if chosen else None,
                "winning_source": chosen["source"] if chosen else None,
                "winning_rank": chosen["rank"] if chosen else None,
                "min_value": minimum if chosen else None,
                "min_count": len(tied) if chosen else None,
            }
        )
    return sums


def calculate(work, out, probe=None):
    out.mkdir(parents=True, exist_ok=True)
    groups = load(work)
    raw = work / "raw"
    raw.mkdir()
    if probe:
        with tarfile.open(BENCH / "landscape_reconstruction/inputs.tar.xz") as tar:
            tar.extractall(work, filter="data")
    else:
        with tarfile.open(OUT / "raw.tar.xz") as tar:
            tar.extractall(raw, filter="data")
    poses, cells, costs = [], [], []
    for (q, r, s), models in sorted(groups.items()):
        stem = f"{q}-{r}-{s}"
        log = raw / (stem + ".log")
        if probe:
            fx = work / "KEAP1"
            center = json.loads((fx / r / "metadata.json").read_text())["center"]
            cmd = [
                str(probe),
                str(fx / r / "receptor.pdbqt"),
                str(fx / q / "ligand.pdbqt"),
                *map(str, center),
                *(str(work / m["file"]) for m in models),
            ]
            (raw / (stem + ".argv.json")).write_text(json.dumps(cmd, indent=2) + "\n")
            cost = execute(cmd, log, 180)
            assert cost["exit"] in (0, 1)
            costs.append(
                dict(query=q, receiver=r, seed=s, probe_sha256=digest(probe), **cost)
            )
        native = scores(log.read_text(), models)
        poses.extend(native)
        cells.extend(winners(native))
    csvfile(out / "poses.csv", poses)
    csvfile(out / "cells.csv", cells)
    if probe:
        csvfile(out / "costs.csv", costs)
        with tarfile.open(out / "raw.tar.xz", "w:xz") as tar:
            for f in sorted(raw.iterdir()):
                tar.add(f, arcname=f.name)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("probe", type=lambda x: Path(x).resolve(), nargs="?")
    a = p.parse_args()
    with tempfile.TemporaryDirectory() as d:
        if a.probe:
            calculate(Path(d), OUT, a.probe)
        else:
            out = Path(d) / "out"
            calculate(Path(d), out)
            for f in out.iterdir():
                assert f.read_bytes() == (OUT / f.name).read_bytes()
