"""Execute native Vina CLIs with immutable individual receipts (Linux, Python 3.10+)."""

import argparse
import concurrent.futures
import csv
import fcntl
import hashlib
import json
import os
import platform
import re
import signal
import subprocess
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
PRIMARY_SEED = 410017
REPEAT_SEED = 410029
THREAD_ENV = {"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"}
NOMINAL = [
    "--exhaustiveness",
    "3",
    "--max_evals",
    "12000",
    "--num_modes",
    "9",
    "--energy_range",
    "100",
]


def encode(value):
    return json.dumps(
        value, sort_keys=True, separators=(",", ":"), allow_nan=False
    ).encode()


def digest(data):
    return hashlib.sha256(data).hexdigest()


def sha(path):
    return digest(path.read_bytes())


def rows(path):
    if path.suffix == ".jsonl":
        return [json.loads(line) for line in path.read_text().splitlines()]
    if path.suffix == ".json":
        obj = json.loads(path.read_text())
        return obj if isinstance(obj, list) else obj["tasks"]
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t" if path.suffix == ".tsv" else ","))


def input_inventory(tasks, data):
    inventory = {}
    for task in tasks:
        for field in ("receptor", "ligand", "reference"):
            name = task[field]
            if name not in inventory:
                inventory[name] = sha(data / name)
    return inventory


def freeze(args):
    tasks = rows(args.manifest)
    if not tasks or len({t["task_id"] for t in tasks}) != len(tasks):
        raise ValueError("Empty manifest or duplicate task IDs")
    obj = {
        "manifest_sha256": sha(args.manifest),
        "inputs": input_inventory(tasks, args.data),
        "protocol_sha256": sha(HERE / "PROTOCOL.md"),
        "metrics_sha256": sha(HERE / "METRICS.md"),
        "targets": len({t["target"] for t in tasks}),
        "tasks": len(tasks),
    }
    content = json.dumps(obj, sort_keys=True, indent=2) + "\n"
    if args.lock.exists() and args.lock.read_text() != content:
        raise ValueError("Refusing to replace a different freeze")
    args.lock.write_text(content)


def verify_cache(root, record):
    return all(
        (root / record[field]).is_file()
        and sha(root / record[field]) == record[field + "_sha256"]
        for field in ("log", "pose")
        if record.get(field)
    )


def native(cli, directory, timeout):
    start = time.monotonic()
    with (directory / "native.log").open("wb") as log:
        process = subprocess.Popen(
            cli,
            cwd=directory,
            stdout=log,
            stderr=subprocess.STDOUT,
            start_new_session=True,
            env=dict(os.environ, **THREAD_ENV),
        )
        timed_out = False
        while True:
            pid, status, usage = os.wait4(process.pid, os.WNOHANG)
            if pid:
                break
            if time.monotonic() - start >= timeout:
                os.killpg(process.pid, signal.SIGKILL)
                _, status, usage = os.wait4(process.pid, 0)
                timed_out = True
                break
            time.sleep(0.01)
        process.returncode = os.waitstatus_to_exitcode(status)
    return {
        "exit_code": process.returncode,
        "timed_out": timed_out,
        "cpu_s": usage.ru_utime + usage.ru_stime,
        "wall_s": time.monotonic() - start,
        "peak_rss_kib": usage.ru_maxrss,
    }


def counters(log):
    stages = dict(hunt_evals=[], second_evals=[], explicit_evals=[])
    for line in log.splitlines():
        if not line.startswith(("Search trajectory:", "Search counters:")):
            continue
        for key, value in re.findall(
            r"(hunt_evals|second_evals|explicit_evals)=(\d+)", line
        ):
            stages[key].append(int(value))
    return {key: sum(values) if values else None for key, values in stages.items()}


def run_one(task, engine, seed, regime, flags, manifest_lock, inventory, args):
    cli_keys = [f"{k}_{a}" for k in ("center", "size") for a in "xyz"]
    fixed = ["--cpu", "1", "--seed", str(seed)]
    for name in cli_keys:
        fixed.extend(["--" + name, str(task[name])])
    entry = args.engines[engine]
    fixed += flags + entry["flags"]
    signed = dict(
        task_id=task["task_id"],
        engine=engine,
        seed=seed,
        regime=regime,
        elf_sha256=entry["hash"],
        source_commit=entry["commit"],
        receptor_sha256=inventory[task["receptor"]],
        ligand_sha256=inventory[task["ligand"]],
        protocol_sha256=args.protocol_id,
        options=fixed,
        timeout_s=args.timeout,
    )
    if "reference" in task:
        signed["reference_sha256"] = inventory[task["reference"]]
    if "search_anchor" in task:
        signed["search_anchor_sha256"] = inventory[task["search_anchor"]]
    key = digest(encode(signed))
    relative = Path("jobs") / key[:2] / key
    dest = args.out / relative
    dest.parent.mkdir(parents=True, exist_ok=True)
    with (dest.parent / (key + ".lock")).open("a") as f:
        fcntl.flock(f, fcntl.LOCK_EX)
        if (dest / "receipt.json").exists():
            record = json.loads((dest / "receipt.json").read_text())
            if (
                record["key"] != key
                or any(record.get(k) != v for k, v in signed.items())
                or not verify_cache(args.out, record)
            ):
                raise RuntimeError(f"Corrupt receipt {dest}")
            return record
        with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
            wd = Path(tmp)
            cmd = [
                str(entry["path"]),
                "--receptor",
                str(args.data / task["receptor"]),
                "--ligand",
                str(args.data / task["ligand"]),
                "--out",
                "pose.pdbqt",
                *fixed,
            ]
            timing = native(cmd, wd, args.timeout)
            pose = wd / "pose.pdbqt"
            log = wd / "native.log"
            n = (
                sum(line.startswith("ENDMDL") for line in pose.read_text().splitlines())
                if pose.is_file()
                else 0
            )
            status = (
                "timeout"
                if timing["timed_out"]
                else "failed"
                if timing["exit_code"]
                else "ok"
                if n
                else "empty"
            )
            record = dict(
                signed,
                **timing,
                **counters(log.read_text(errors="replace")),
                key=key,
                status=status,
                published_n=n,
                original_freeze=manifest_lock,
                host=args.host,
                log=str(relative / log.name),
                log_sha256=sha(log),
                pose=str(relative / pose.name) if pose.is_file() else None,
                pose_sha256=sha(pose) if pose.is_file() else None,
            )
            (wd / "receipt.json").write_bytes(encode(record) + b"\n")
            wd.rename(dest)
        return record


def publish_plan(directory, plan):
    """Allow other shards and checkpoints to read only a complete immutable plan."""
    payload = encode(plan)
    path = directory / ("plan-" + digest(payload)[:16] + ".json")
    if not path.exists():
        with tempfile.NamedTemporaryFile(
            dir=directory, prefix=".plan-", delete=False
        ) as f:
            tmp = Path(f.name)
            f.write(payload)
        try:
            try:
                path.hardlink_to(tmp)
            except FileExistsError:
                pass  # A concurrent shard already published the same schedule.
        finally:
            tmp.unlink()
    if path.read_bytes() != payload:
        raise ValueError(f"Existing frozen plan differs: {path}")


def load(args):
    lock = json.loads(args.lock.read_text())
    tasks = rows(args.manifest)
    inv = input_inventory(tasks, args.data)
    if (
        sha(args.manifest) != lock["manifest_sha256"]
        or inv != lock["inputs"]
        or any(
            sha(HERE / file) != lock[key]
            for file, key in [
                ("PROTOCOL.md", "protocol_sha256"),
                ("METRICS.md", "metrics_sha256"),
            ]
        )
    ):
        raise ValueError("Frozen inputs or protocol differ")
    paths = json.loads(args.bins.read_text())
    specs = {e["engine"]: e for e in rows(args.versions)}
    engines = {}
    for name in args.engine.split(","):
        spec = specs[name]
        path = Path(paths[name]).resolve()
        actual = sha(path)
        if actual != spec["elf_sha256"]:
            raise ValueError(f"ELF mismatch for {name}: {actual}")
        flags = spec.get("flags", "").split()
        # Passive logging is available only in some historical implementations.
        if "--search_counters" in subprocess.check_output(
            [path, "--help_advanced"], text=True
        ):
            flags.append("--search_counters")
        engines[name] = dict(path=path, hash=actual, commit=spec["commit"], flags=flags)
    args.engines = engines
    args.protocol_id = digest(encode([lock["metrics_sha256"], lock["protocol_sha256"]]))
    cpu_model = next(
        (
            s.split(":", 1)[1].strip()
            for s in Path("/proc/cpuinfo").read_text().splitlines()
            if s.startswith("model name")
        ),
        "unknown",
    )
    args.host = {
        "arch": platform.machine(),
        "cpu": cpu_model,
        "kernel": platform.release(),
    }
    return tasks, sha(args.lock), inv


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["freeze", "run", "export"])
    p.add_argument("--manifest", type=Path)
    p.add_argument("--lock", type=Path)
    p.add_argument("--data", type=Path)
    p.add_argument("--out", type=Path)
    p.add_argument("--bins", type=Path)
    p.add_argument("--versions", type=Path, default=HERE / "engine_lock.csv")
    p.add_argument("--engine", default="official,parent,stable")
    p.add_argument(
        "--regime", choices=["nominal", "native", "transfer"], default="nominal"
    )
    p.add_argument("--repeat", action="store_true", help="Run prespecified second seed")
    p.add_argument(
        "--calibration",
        type=Path,
        help="JSON engine → confirmed cap, single historical calibration",
    )
    p.add_argument(
        "--full-native",
        action="store_true",
        help="Extend a separately registered native run to every frozen task; reuse the existing native subset",
    )
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument(
        "--reverse",
        action="store_true",
        help="Consume the same immutable schedule from its other end",
    )
    p.add_argument(
        "--shards",
        type=int,
        default=1,
        help="Distribute a single registered schedule across workers",
    )
    p.add_argument("--shard-index", type=int, default=0, help="Zero-based worker shard")
    p.add_argument("--timeout", type=int, default=900)
    a = p.parse_args()
    if a.action == "freeze":
        freeze(a)
        return
    a.out = a.out.resolve()
    a.out.mkdir(parents=True, exist_ok=True)
    if a.action == "export":
        recs = [
            json.loads(f.read_text())
            for f in sorted((a.out / "jobs").glob("*/*/receipt.json"))
        ]
        if not all(verify_cache(a.out, r) for r in recs):
            raise ValueError("Results changed on disk")
        (a.out / "runs.jsonl").write_bytes(b"".join(encode(r) + b"\n" for r in recs))
        return
    a.data = a.data.resolve()
    tasks, locked, inv = load(a)

    # Deterministic order and bounded cross-version comparisons in interrupted batches.
    def order(t):
        return digest(t["task_id"].encode())

    tasks = sorted(tasks, key=order)
    subset = {}
    for t in tasks:
        subset.setdefault(t["family"], t["task_id"])
    if a.full_native and (a.regime != "native" or a.repeat):
        p.error("--full-native is for the full primary-seed native-default schedule")
    if (
        (a.regime == "native" and not a.full_native)
        or a.regime == "transfer"
        or a.repeat
    ):
        tasks = [t for t in tasks if t["task_id"] in subset.values()]
    seed = REPEAT_SEED if a.repeat else PRIMARY_SEED
    work = []
    for t in tasks:
        for e in a.engines:
            variants = [(a.regime, seed, [] if a.regime == "native" else NOMINAL)]
            if a.regime == "transfer":
                cap = json.loads(a.calibration.read_text())[e]
                if not isinstance(cap, int) or cap <= 0:
                    raise ValueError(f"No confirmed cap for {e}")
                variants = [
                    (
                        "transfer",
                        410057,
                        [
                            "--max_evals",
                            str(cap),
                            "--exhaustiveness",
                            "1",
                            "--num_modes",
                            "9",
                            "--energy_range",
                            "100",
                        ],
                    )
                ]
            work += [
                (t, e, s, reg, flags, locked, inv, a) for reg, s, flags in variants
            ]
    plan = [(t["task_id"], e, s, reg, flags) for t, e, s, reg, flags, *_ in work]
    publish_plan(a.out, plan)
    if not 0 <= a.shard_index < a.shards or a.jobs < 1:
        p.error("Invalid worker count or shard index")
    work = work[a.shard_index :: a.shards]
    if a.reverse:
        work.reverse()
    with concurrent.futures.ThreadPoolExecutor(max_workers=a.jobs) as pool:
        statuses = {}
        for r in pool.map(lambda job: run_one(*job), work):
            statuses[r["status"]] = statuses.get(r["status"], 0) + 1
    print(json.dumps(statuses, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
