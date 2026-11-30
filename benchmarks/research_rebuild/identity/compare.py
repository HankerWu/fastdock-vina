"""Check opt-in off state and frozen-coordinate CLI scores without using reference poses."""

import argparse
import csv
import hashlib
import json
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

STAGES = ("hunt_evals", "second_evals", "explicit_evals")
OPTS = [
    "--exhaustiveness",
    "3",
    "--max_evals",
    "12000",
    "--num_modes",
    "9",
    "--energy_range",
    "100",
    "--search_counters",
]
GEOMETRY = ["center_x", "center_y", "center_z", "size_x", "size_y", "size_z"]


def digest(data):
    return hashlib.sha256(data).hexdigest()


def save(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def options(task):
    return [v for k in GEOMETRY for v in ("--" + k, str(task[k]))]


def call(binary, args, folder):
    folder.mkdir(exist_ok=True, parents=True)
    proc = subprocess.run(
        [str(binary), *args],
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        cwd=folder,
        timeout=900,
    )
    (folder / "stdout.log").write_bytes(proc.stdout)
    (folder / "args.json").write_text(json.dumps(args, indent=2) + "\n")
    proc.check_returncode()
    return proc.stdout.decode()


def sentinel(args, binaries):
    with args.tasks.open() as f:
        tasks = list(csv.DictReader(f))
    reps = {}
    for t in sorted(tasks, key=lambda t: digest(t["task_id"].encode())):
        reps.setdefault(t["family"], t)
    assert len(reps) == 12
    seeds = [410017] if args.all_primary else [410017, 410029]
    selected = tasks if args.all_primary else list(reps.values())
    snapshots = {}
    for p in args.archive.glob("jobs/*/*/receipt.json"):
        r = json.loads(p.read_text())
        if r["engine"] == "stable" and r["regime"] == "nominal" and r["seed"] in seeds:
            snapshots[r["task_id"], r["seed"]] = r

    def paired(item):
        t, seed = item
        task = t["task_id"]
        rec = args.inputs / t["receptor"]
        lig = args.inputs / t["ligand"]
        common = [
            "--receptor",
            str(rec),
            "--ligand",
            str(lig),
            "--cpu",
            "1",
            "--seed",
            str(seed),
            *options(t),
            *OPTS,
            "--out",
            "pose.pdbqt",
        ]
        archive = snapshots.get((task, seed))
        result = {
            "task_id": task,
            "family": t["family"],
            "seed": seed,
            "receptor_sha256": digest(rec.read_bytes()),
            "ligand_sha256": digest(lig.read_bytes()),
        }
        for name, binary in binaries.items():
            if name == "stable" and args.all_primary:
                if not archive:
                    raise ValueError("Missing archived primary result")
                path = args.archive / archive["pose"]
                payload = path.read_bytes()
            else:
                folder = args.out / "raw" / f"{task}.{seed}.{name}"
                call(binary, common, folder)
                payload = (folder / "pose.pdbqt").read_bytes()
            result[name] = digest(payload)
        if archive:
            assert result["receptor_sha256"] == archive["receptor_sha256"]
            assert result["ligand_sha256"] == archive["ligand_sha256"]
            assert result["stable"] == archive["pose_sha256"]
        result["archive_key"] = archive["key"] if archive else ""
        result["equal"] = result["candidate"] == result["stable"]
        return result

    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        rows = list(pool.map(paired, [(t, seed) for t in selected for seed in seeds]))
    save(args.out / "cells.csv", rows)
    print("sentinel", len(rows), sum(p["equal"] for p in rows), flush=True)


def scores(args, binaries):
    groups = []
    expected_seeds = {"410017", "410029"} if args.regime == "nominal" else {"410017"}
    lookup = {}
    for p in sorted(
        (args.experiment / "raw").glob(f"{args.regime}.FOLR1_4LRH_4LRH.*.pdbqt")
    ):
        _, _, arm, seed, _ = p.name.split(".")
        r = json.loads(p.with_suffix(".json").read_text())
        assert digest(p.read_bytes()) == r["pose_sha256"]
        task = r["task"]
        for rank, block in enumerate(p.read_bytes().split(b"ENDMDL")[:-1], 1):
            lines = block.strip().splitlines()
            assert lines[0].startswith(b"MODEL")
            stripped = (
                b"\n".join(line for line in lines[1:] if not line.startswith(b"REMARK"))
                + b"\n"
            )
            key = digest(stripped)
            groups.append(
                dict(arm=arm, seed=seed, rank=rank, coordinates_input_sha256=key)
            )
            lookup[key] = stripped
    assert {(g["arm"], g["seed"]) for g in groups} == {
        (arm, seed)
        for arm in ("official", "parent", "stable", "iid", "halton")
        for seed in expected_seeds
    }
    rec = args.experiment / "inputs" / task["receptor"]
    selector = re.compile(
        r"^(?:Estimated Free Energy of Binding\s*|\([1-4]\) [^:]+|\s+(?:Ligand|Flex\s*)[^:]*)\s*:\s*([-+.0-9]+)\s*\(kcal/mol\)",
        re.MULTILINE,
    )

    def scored(item):
        key, data = item
        path = args.out / "raw" / "frozen" / key
        path.mkdir(parents=True, exist_ok=True)
        pose = path / "pose.pdbqt"
        pose.write_bytes(data)
        values = {}
        for arm, binary in binaries.items():
            log = call(
                binary,
                [
                    "--receptor",
                    str(rec),
                    "--ligand",
                    str(pose),
                    "--cpu",
                    "1",
                    "--seed",
                    "410017",
                    "--score_only",
                    *options(task),
                ],
                path / arm,
            )
            values[arm] = selector.findall(log)
            assert len(values[arm]) == 10, (values[arm], log)
        return key, values

    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        cache = dict(pool.map(scored, lookup.items()))
    for g in groups:
        values = cache[g["coordinates_input_sha256"]]
        g.update({k: " ".join(v) for k, v in values.items()})
        g["equal"] = values["stable"] == values["candidate"]
    save(args.out / "frozen.csv", groups)
    print(
        "frozen", len(groups), len(cache), sum(p["equal"] for p in groups), flush=True
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("mode", choices=["sentinel", "scores"])
    p.add_argument("--candidate", type=Path, required=True)
    p.add_argument("--stable", type=Path, required=True)
    p.add_argument("--tasks", type=Path)
    p.add_argument("--archive", type=Path)
    p.add_argument("--inputs", type=Path)
    p.add_argument("--experiment", type=Path)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--all-primary", action="store_true")
    p.add_argument("--regime", choices=["nominal", "native"], default="nominal")
    a = p.parse_args()
    bins = {"candidate": a.candidate.resolve(), "stable": a.stable.resolve()}
    a.out = a.out.resolve()
    a.out.mkdir(parents=True, exist_ok=True)
    for k in ("experiment", "archive", "inputs", "tasks"):
        if getattr(a, k) is not None:
            setattr(a, k, getattr(a, k).resolve())
    (a.out / "binary_sha256.json").write_text(
        json.dumps({k: digest(v.read_bytes()) for k, v in bins.items()}, indent=2)
        + "\n"
    )
    if a.mode == "sentinel":
        sentinel(a, bins)
    else:
        scores(a, bins)
