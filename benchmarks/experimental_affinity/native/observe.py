"""Rerun the matched upstream grid with passive observers and certify whole poses."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import io
import json
from pathlib import Path
import re
import sys
import tarfile

FIELDS = ("hunt_evals", "second_evals", "explicit_evals")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def identities(repo):
    return json.loads((repo / "benchmarks/transition_validation/counters/binaries.json").read_text())


def certify(stock_path, observer_path, lock):
    s, r = [json.loads(p.read_text()) for p in (stock_path, observer_path)]
    fields = ("arm", "argv", "inputs", "regime", "seed", "task", "timeout_s")
    status = "certified"
    if any(s[k] != r[k] for k in fields) or r["binary_sha256"] != lock[s["arm"]]:
        raise ValueError("Unmatched observer design " + stock_path.name)
    for row, path in [(s, stock_path), (r, observer_path)]:
        if (sha(path.with_suffix(".log")) != row["log_sha256"] or
                (sha(path.with_suffix(".pdbqt")) if path.with_suffix(".pdbqt").exists() else None)
                != row["pose_sha256"]):
            raise ValueError("Changed files " + path.name)
    if s["status"] != "ok" or r["status"] != "ok" or s["exit_code"] != 0 or r["exit_code"] != 0:
        status = "run_failure"
    elif r["pose_sha256"] != s["pose_sha256"]:
        status = "different_pose"
    log = observer_path.with_suffix(".log").read_text()
    counts = {key: [int(v) for v in re.findall(r"\b" + key + r"=(\d+)", log)] for key in FIELDS}
    trajectories = 8 if s["regime"] == "native" else 2
    if [len(v) for v in counts.values()] != [trajectories, trajectories, 1] and status == "certified":
        status = "incomplete_telemetry"
    values = {k: sum(v) if status == "certified" else None for k, v in counts.items()}
    if status == "certified" and r["counters"] != values:
        raise ValueError("Counter receipt differs from raw log")
    return dict(budget="native" if s["regime"] == "native" else "nominal",
        receptor=s["task"]["task_id"][:4], compound=s["task"]["compound"], arm=s["arm"], seed=s["seed"],
        certificate=status, stock_exit=s["exit_code"], observer_exit=r["exit_code"],
        stock_elf=s["binary_sha256"], observer_elf=r["binary_sha256"],
        stock_pose=s["pose_sha256"], observer_pose=r["pose_sha256"],
        observer_cpu_s=r["cpu_s"], observer_wall_s=r["wall_s"], observer_rss_kib=r["peak_rss_kib"],
        **values)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo", type=Path)
    p.add_argument("fresh", type=Path, help="The completed 32-job run_subset.py working directory")
    p.add_argument("--jobs", type=int, default=5)
    a = p.parse_args()
    repo, fresh = a.repo.resolve(), a.fresh.resolve()
    sys.path.insert(0, str(repo / "benchmarks/research_rebuild/native"))
    from run import launch
    lock = identities(repo)
    area = fresh / "observers"
    binary_dir = area / "binaries"
    binary_dir.mkdir(parents=True, exist_ok=True)
    (area / "raw").mkdir(exist_ok=True)
    inputs = area / "inputs"
    if inputs.is_symlink():
        raise ValueError("Use a new observer directory with a physical inputs directory")
    inputs.mkdir(exist_ok=True)
    for original in (fresh / "inputs").iterdir():
        if not original.is_file():
            continue
        copy = inputs / original.name
        if not copy.exists():
            copy.write_bytes(original.read_bytes())
        if sha(copy) != sha(original):
            raise ValueError(copy)
    source = repo / "benchmarks/diverse100/native_extension/hosted_counters"
    spec = json.loads((source / "observers.json").read_text())
    data = bytearray()
    for part in spec["parts"]:
        path = source / part["file"]
        if sha(path) != part["sha256"]:
            raise ValueError(path)
        data.extend(path.read_bytes())
    if hashlib.sha256(data).hexdigest() != spec["archive_sha256"]:
        raise ValueError("Observer bundle")
    bins = {}
    with tarfile.open(fileobj=io.BytesIO(data)) as archive:
        for arm, identity in lock.items():
            path = binary_dir / identity
            if not path.exists():
                path.write_bytes(archive.extractfile(identity).read())
                path.chmod(0o755)
            if sha(path) != identity:
                raise ValueError(path)
            bins[arm] = path
    jobs = []
    for path in sorted((fresh / "raw").glob("*.json")):
        job = json.loads(path.read_text())
        if job["arm"] in lock:
            options = job["argv"]
            box = options[options.index("--center_x"):options.index("--seed")]
            jobs.append((path, (job["regime"], job["task"], job["arm"], job["seed"], box), job["timeout_s"]))
    if len(jobs) != 16:
        raise ValueError("Expected 16 upstream matched stock receipts")
    def run_job(row):
        path, cell, timeout = row
        launch(cell, area, bins, lock, timeout)
        return certify(path, area / "raw" / path.name, lock)
    with ThreadPoolExecutor(a.jobs) as pool:
        certs = list(pool.map(run_job, jobs))
    print(json.dumps({k: sum(c["certificate"] == k for c in certs) for k in sorted({c["certificate"] for c in certs})}))


if __name__ == "__main__":
    main()
