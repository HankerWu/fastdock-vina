"""Replay native upstream jobs with authenticated passive observers and certify each pose pool."""

import argparse
import csv
import hashlib
import importlib.util
import json
import os
import re
import tarfile
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
BENCH = Path(os.environ.get("FASTDOCK_ROOT", HERE.parents[1])) / "benchmarks"
spec = importlib.util.spec_from_file_location(
    "diverse100_native", BENCH / "diverse100/run.py"
)
runner = importlib.util.module_from_spec(spec)
spec.loader.exec_module(runner)
fields = ("hunt_evals", "second_evals", "explicit_evals")


def read_json(path):
    return json.loads(path.read_text())


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def replay(args, task, stock, binary):
    key = stock["key"]
    directory = args.cache / key
    directory.mkdir(parents=True, exist_ok=True)
    receipt = directory / "receipt.json"
    if receipt.exists():
        saved = read_json(receipt)
        if (
            saved["stock_pose_sha256"] == stock["pose_sha256"]
            and saved["observer_sha256"] == sha(binary)
            and sha(directory / "native.log") == saved["log_sha256"]
        ):
            return saved
        raise ValueError("invalid cached observer " + key)
    if sha(args.stock / stock["pose"]) != stock["pose_sha256"]:
        raise ValueError("stock pool checksum changed: " + key)
    for field in ("receptor", "ligand"):
        if sha(args.data / task[field]) != stock[field + "_sha256"]:
            raise ValueError("input checksum mismatch")
    query = [
        str(binary),
        "--receptor",
        str(args.data / task["receptor"]),
        "--ligand",
        str(args.data / task["ligand"]),
        "--out",
        "pose.pdbqt",
        *stock["options"],
    ]
    (directory / "pose.pdbqt").unlink(missing_ok=True)
    timing = runner.native(query, directory, stock["timeout_s"])
    log = directory / "native.log"
    pose = directory / "pose.pdbqt"
    pose_hash = sha(pose) if pose.is_file() else ""
    found = {
        k: re.findall(r"\b" + k + r"=(\d+)", log.read_text(errors="replace"))
        for k in fields
    }
    n_traj = (
        int(stock["options"][stock["options"].index("--exhaustiveness") + 1])
        if "--exhaustiveness" in stock["options"]
        else 8
    )
    counts_valid = [len(found[k]) for k in fields] == [n_traj, n_traj, 1]
    status = (
        "certified"
        if (
            timing["exit_code"] == 0
            and pose_hash == stock["pose_sha256"]
            and counts_valid
        )
        else "uncertified"
    )
    saved = dict(
        key=key,
        engine=stock["engine"],
        source_commit=stock["source_commit"],
        task_id=task["task_id"],
        seed=stock["seed"],
        stock_elf_sha256=stock["elf_sha256"],
        observer_sha256=sha(binary),
        stock_pose_sha256=stock["pose_sha256"],
        observer_pose_sha256=pose_hash,
        log_sha256=sha(log),
        status=status,
        **{
            k: (sum(map(int, v)) if status == "certified" else None)
            for k, v in found.items()
        },
        **{"observer_" + k: v for k, v in timing.items()},
    )
    # The stock byte stream is already archived. Mismatching pools are retained for diagnosis.
    if status == "certified":
        pose.unlink()
    tmp = receipt.with_suffix(".tmp")
    tmp.write_text(json.dumps(saved, sort_keys=True) + "\n")
    tmp.replace(receipt)
    return saved


def main(a):
    for k in ("data", "stock", "cache", "build", "out"):
        setattr(a, k, getattr(a, k).resolve())
    tasks = {r["task_id"]: r for r in runner.rows(a.manifest)}
    first_by_family = {}
    for task_id in sorted(
        tasks, key=lambda name: hashlib.sha256(name.encode()).hexdigest()
    ):
        first_by_family.setdefault(tasks[task_id]["family"], task_id)
    priority = set(first_by_family.values())

    if a.category_sample:
        tasks = {k: v for k, v in tasks.items() if k in priority}

    def job_order(job):
        role, task_id = job[0]
        if a.regime == "native":
            return -job[1]["cpu_s"], role, task_id
        return (
            task_id not in priority,
            hashlib.sha256(task_id.encode()).hexdigest(),
            role,
        )

    a.cache.mkdir(exist_ok=True, parents=True)
    a.out.mkdir(exist_ok=True, parents=True)
    fingerprints = read_json(BENCH / "transition_validation/counters/binaries.json")
    binaries = {arm: a.build / arm / "vina" for arm in ("official", "parent")}
    if {k: sha(v) for k, v in binaries.items()} != fingerprints:
        raise ValueError(
            "observer ELF differs from authenticated transition_validation/counters"
        )
    want = {(role, t) for role in binaries for t in tasks}
    done = {}
    last_progress = time.monotonic()
    while len(done) < len(want):
        jobs = []
        for f in a.stock.glob("jobs/*/*/receipt.json"):
            record = read_json(f)
            k = record["engine"], record["task_id"]
            if (
                k not in want
                or k in done
                or record["regime"] != a.regime
                or record["seed"] != a.seed
            ):
                continue
            if record["status"] != "ok":
                done[k] = dict(
                    key=record["key"], engine=k[0], task_id=k[1], status="stock_failed"
                )
                continue
            jobs.append((k, record))
        if jobs:

            def run(job):
                k, r = job
                return k, replay(a, tasks[k[1]], r, binaries[k[0]])

            with ThreadPoolExecutor(a.workers) as pool:
                for k, r in pool.map(run, sorted(jobs, key=job_order)):
                    done[k] = r
            last_progress = time.monotonic()
        elif len(done) < len(want):
            if time.monotonic() - last_progress > a.wait:
                break
            time.sleep(5)
    columns = [
        "key",
        "engine",
        "task_id",
        "status",
        "seed",
        "source_commit",
        "stock_elf_sha256",
        "observer_sha256",
        "stock_pose_sha256",
        "observer_pose_sha256",
        "log_sha256",
        *fields,
        "observer_exit_code",
        "observer_timed_out",
        "observer_cpu_s",
        "observer_wall_s",
        "observer_peak_rss_kib",
    ]
    with (a.out / "certification.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=columns)
        w.writeheader()
        for k in sorted(want):
            w.writerow(
                done.get(k, dict(engine=k[0], task_id=k[1], status="waiting_stock"))
            )
    with tarfile.open(a.out / "observer_logs.tar.xz", "w:xz", preset=3) as t:
        for k, r in sorted(done.items()):
            for name in ("native.log", "pose.pdbqt"):
                p = a.cache / r["key"] / name
                if p.exists():
                    t.add(p, arcname=r["key"] + "/" + name)
    summary = {
        "requested": len(want),
        "observed_status": dict(Counter(r["status"] for r in done.values())),
        "waiting_stock": len(want) - len(done),
        "build_receipt": "benchmarks/transition_validation/counters/binaries.json",
        "build_script": "benchmarks/transition_validation/counters/build.sh",
        "observer_sha256": fingerprints,
        "patch_sha256": sha(BENCH / "pair_gradient/upstream_counts.patch"),
        "instrument_script_sha256": sha(BENCH / "cumulative/affinity/instrument.py"),
        "seed": a.seed,
        "regime": a.regime,
        "semantics": "Actual quasi-Newton energy+gradient evaluations in capped hunt, second local refinement, and explicit refinement. Distinct energy-only evaluations are uninstrumented. Observer cost is separate from stock cost.",
    }
    (a.out / "summary.json").write_text(
        json.dumps(summary, sort_keys=True, indent=2) + "\n"
    )
    print(summary, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("manifest", "data", "stock", "cache", "build", "out"):
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--regime", choices=("nominal", "native"), default="nominal")
    p.add_argument("--seed", type=int, default=410017)
    p.add_argument("--category-sample", action="store_true")
    p.add_argument("--workers", type=int, default=3)
    p.add_argument("--wait", type=float, default=180)
    main(p.parse_args())
