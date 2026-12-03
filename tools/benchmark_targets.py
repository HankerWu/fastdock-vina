#!/usr/bin/env python3
"""Compare local Vina-compatible executables on a fixed target panel (Linux)."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import fcntl
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import random
import re
import shutil
import socket
import subprocess
from tempfile import TemporaryDirectory, mkdtemp
import time


def read_json(path):
    return json.loads(path.read_text())


def save_json(path, record):
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
    temporary.replace(path)


def digest(path):
    h = sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def records(path, paths):
    data = read_json(path)
    for row in data:
        for field in paths:
            row[field] = str((path.parent / row[field]).resolve(strict=True))
    return data


def pose_result(path):
    """Hash scores and atom coordinates at the CLI's published precision."""
    score = None
    models = []
    atoms = None
    for line in path.read_text(encoding="ascii").splitlines():
        if line.startswith("MODEL "):
            if atoms is not None:
                raise ValueError("incomplete model before next MODEL")
            atoms, score = [], None
        elif line.startswith("REMARK VINA RESULT:") and atoms is not None and score is None:
            score = float(line.split()[3])
        elif line.startswith(("ATOM  ", "HETATM")) and atoms is not None:
            xyz = [float(line[i:i+8]) for i in (30, 38, 46)]
            if not all(map(math.isfinite, xyz)):
                raise ValueError("invalid coordinate")
            atoms.append((line[6:11].strip(), line[12:16].strip(), line[77:].strip(), *xyz))
        elif line.startswith("ENDMDL"):
            if not atoms or score is None or not math.isfinite(score):
                raise ValueError("unscored or empty model")
            models.append((score, atoms))
            atoms = None
    if not models or atoms is not None:
        raise ValueError("no complete docked pose")
    return {
        "pose_sha256": sha256(json.dumps(models, separators=(",", ":")).encode()).hexdigest(),
        "pdbqt_sha256": digest(path),
        "modes": len(models),
        "best_kcal_mol": models[0][0],
    }


def run_engine(engine, case, opts, cores, work, destination, order):
    pose = work / "output.pdbqt"
    pose.unlink(missing_ok=True)
    log = work / "cli.log"
    command = ["taskset", "-c", ",".join(map(str, cores)), engine["binary"],
               "--scoring", "vina", "--receptor", str(work / "receptor.pdbqt"),
               "--ligand", str(work / "ligand.pdbqt"), "--config", str(work / "box.txt"),
               "--cpu", str(len(cores)), "--exhaustiveness", str(opts["exhaustiveness"]),
               "--max_evals", str(opts["max_evals"]), "--num_modes", str(opts["num_modes"]),
               "--seed", str(opts["seed"]), "--verbosity", "0", "--out", str(pose)]
    start_utc = datetime.now(timezone.utc).isoformat()
    with log.open("wb") as output:
        start = time.monotonic()
        child = subprocess.Popen(command, stdout=output, stderr=subprocess.STDOUT)
        _, status, usage = os.wait4(child.pid, 0)
        elapsed = time.monotonic() - start
        child.returncode = os.waitstatus_to_exitcode(status)
    row = {"target_id": case["target_id"], "target": case["target"], "engine": engine["id"],
           "seed": opts["seed"], "order": order, "cores": cores, "started_utc": start_utc,
           "wall_s": elapsed, "cpu_s": usage.ru_utime + usage.ru_stime,
           "peak_rss_kib": usage.ru_maxrss, "exit_code": child.returncode, "success": False}
    prefix = destination / engine["id"]
    shutil.copyfile(log, prefix.with_suffix(".log"))
    if child.returncode:
        row["error"] = log.read_text(errors="replace")[-1400:]
    else:
        try:
            row.update(pose_result(pose))
            shutil.copyfile(pose, prefix.with_suffix(".pdbqt"))
            row["success"] = True
        except (OSError, ValueError) as exc:
            row["error"] = str(exc)
    save_json(prefix.with_suffix(".json"), row)
    return row


def run_group(group_index, frozen, root, retry):
    opts, engines = frozen["search"], frozen["engines"]
    groups = frozen["cores"]
    for index in range(group_index, len(frozen["panel"]), len(groups)):
        case = frozen["panel"][index]
        dest = root / "cases" / case["target_id"]
        dest.mkdir(parents=True, exist_ok=True)
        completed = [dest / (e["id"] + ".json") for e in engines if (dest / (e["id"] + ".json")).exists()]
        if len(completed) == len(engines) and (not retry or all(read_json(p)["success"] for p in completed)):
            continue
        artifacts = [dest / (e["id"] + ext) for e in engines for ext in (".json", ".json.tmp", ".log", ".pdbqt")]
        artifacts = [p for p in artifacts if p.exists()]
        if artifacts:
            # Keep interrupted/failed timings, then rerun the entire target for a contemporaneous reference.
            archive = Path(mkdtemp(prefix="attempt-", dir=dest))
            for previous in artifacts:
                previous.replace(archive / previous.name)
        shift = index % len(engines)
        ordered = engines[shift:] + engines[:shift]
        if (index // len(engines)) % 2:
            ordered = list(reversed(ordered))
        with TemporaryDirectory(prefix="fastdock-target-") as tmp:
            work = Path(tmp)
            for key, name in (("receptor", "receptor.pdbqt"), ("ligand", "ligand.pdbqt"), ("box", "box.txt")):
                shutil.copyfile(case[key], work / name)
                if digest(work / name) != case[key + "_sha256"]:
                    raise ValueError(f"{case['target_id']} {key} changed after panel freeze")
            for order, entry in enumerate(ordered):
                row = run_engine(entry, case, opts, groups[group_index], work, dest, order)
                if not row["success"]:
                    print(case["target_id"], entry["id"], row["error"][-320:], flush=True)
        print("finished", case["target_id"], flush=True)


def freeze(config_path, cfg):
    panel = records(config_path.parent / cfg["panel"], ("receptor", "ligand", "box"))
    engines = records(config_path.parent / cfg["engines"], ("binary",))
    core_groups = cfg["cores"]
    flat = [core for group in core_groups for core in group]
    if (not flat or len(flat) != len(set(flat)) or len({len(g) for g in core_groups}) != 1
            or not set(flat).issubset(os.sched_getaffinity(0))):
        raise ValueError("expected equal-width disjoint CPU groups in the current affinity mask")
    for rows, key in [(panel, "target_id"), (engines, "id")]:
        ids = [r[key] for r in rows]
        if not ids or len(ids) != len(set(ids)) or any(not re.fullmatch(r"[A-Za-z0-9_-]+", item) for item in ids):
            raise ValueError(f"{key} must be unique and file-safe")
    for case in panel:
        for field in ("receptor", "ligand", "box"):
            actual = digest(Path(case[field]))
            key = field + "_sha256"
            if key in case and actual != case[key]:
                raise ValueError(f"{case['target_id']} {field} differs from the input manifest")
            case[key] = actual
    for engine in engines:
        engine["binary_sha256"] = digest(Path(engine["binary"]))
    random.Random(cfg["order_seed"]).shuffle(engines)
    return {"host": socket.gethostname(), "panel": panel, "engines": engines, "cores": core_groups,
            "order_seed": cfg["order_seed"], "search": cfg["search"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    parser.add_argument("--retry-failures", action="store_true")
    args = parser.parse_args()
    cfg = read_json(args.config)
    root = (args.config.parent / cfg["output"]).resolve()
    root.mkdir(parents=True, exist_ok=True)
    with (root / ".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        frozen = freeze(args.config, cfg)
        manifest = root / "resolved.json"
        if manifest.exists() and read_json(manifest) != frozen:
            raise ValueError("resolved inputs, binaries, host or settings differ; use a new output directory")
        if not manifest.exists():
            save_json(manifest, frozen)
        with ThreadPoolExecutor(len(frozen["cores"])) as pool:
            jobs = [pool.submit(run_group, group, frozen, root, args.retry_failures)
                    for group in range(len(frozen["cores"]))]
            for job in jobs:
                job.result()
        rows = [read_json(p) for p in sorted((root / "cases").glob("*/*.json"))]
        summary = {"planned": len(frozen["panel"])*len(frozen["engines"]), "finished": len(rows),
                   "succeeded": sum(r["success"] for r in rows)}
        save_json(root / "status.json", summary)
        print(summary)
        return int(summary["succeeded"] != summary["planned"])


if __name__ == "__main__":
    raise SystemExit(main())
