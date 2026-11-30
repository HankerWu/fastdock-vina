"""Launch the pre-registered four-source comparisons and retain complete native receipts."""
import argparse
import fcntl
import hashlib
import importlib.util
import json
import os
import re
import subprocess
import sys
import tarfile
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
BENCH = HERE.parents[1]
D100 = BENCH / "diverse100"
sys.path.insert(0, str(D100))
spec = importlib.util.spec_from_file_location("diverse100_run", D100 / "run.py")
panel_run = importlib.util.module_from_spec(spec)
spec.loader.exec_module(panel_run)

ARMS = ("official", "parent", "stable", "halton", "iid")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def restore_inputs(inputs):
    subprocess.run([sys.executable, D100 / "restore_panel.py", inputs], check=True)
    holdings = D100 / "holdout_round/inputs"
    with tarfile.open(holdings / "inputs.tar.xz") as archive:
        archive.extractall(inputs, filter="data")
    for name, identity in json.loads((holdings / "freeze.json").read_text())["inputs"].items():
        if sha(inputs / name) != identity:
            raise ValueError(name)
    archive = BENCH / "geometry_comparison/affinity/inputs.tar.xz"
    if sha(archive) != "cf908040816ff85a7c5a7803e7f08fb3a8bafa8e2d40529b9d62d663b5d4f4c7":
        raise ValueError("Affinity input archive changed")
    with tarfile.open(archive) as src:
        src.extractall(inputs, filter="data")


def prepare(work):
    work.mkdir(parents=True, exist_ok=True)
    inputs = work / "inputs"
    with (work / ".prepare.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if not inputs.is_dir():
            with tempfile.TemporaryDirectory(dir=work) as tmp:
                fresh = Path(tmp) / "inputs"
                fresh.mkdir()
                restore_inputs(fresh)
                fresh.rename(inputs)
        if not (inputs / "prepared/4DJW.box").exists():
            raise ValueError("Incomplete panel input directory")
    tasks = panel_run.rows(D100 / "panel/tasks.csv")
    representatives = {}
    for task in sorted(tasks, key=lambda t: panel_run.digest(t["task_id"].encode())):
        representatives.setdefault(task["family"], task)
    external = dict(task_id="FOLR1_4LRH_4LRH", target="FOLR1", family="binding_protein",
                    split="prospective", task_type="cognate", receptor="4LRH-receptor.pdbqt",
                    ligand="4LRH-ligand.pdbqt", reference="4LRH-reference.json")
    center = json.loads((inputs / "4LRH-metadata.json").read_text())["center"]
    for axis, val in zip("xyz", center):
        external["center_" + axis] = round(val, 6)
        external["size_" + axis] = 26
    return [external, *representatives.values()]


def schedule(tasks):
    for regime in ("native", "nominal"):
        for task in tasks[:1] if regime == "native" else tasks:
            for seed in (410017,) if regime == "native" else (410017, 410029):
                box = [str(v) for k in ("center", "size") for axis in "xyz"
                       for v in ("--" + k + "_" + axis, task[k + "_" + axis])]
                for arm in ARMS:
                    yield (regime, task, arm, seed, box)
    for row in panel_run.rows(BENCH / "geometry_comparison/affinity/panel.csv"):
        if row["target"] == "BACE1":
            for receiver in ("4DJW", "4GID"):
                task = dict(task_id=receiver + "_" + row["compound"], receptor="prepared/" + receiver + ".pdbqt",
                            ligand="prepared/" + row["compound"] + ".pdbqt", target="BACE1", **{
                                k: row[k] for k in ("compound", "assay", "value_nM", "scaffold", "endpoint")})
                for seed in (89513, 89527):
                    for arm in ARMS:
                        yield ("affinity", task, arm, seed, ["--config", "prepared/" + receiver + ".box"])


def launch(spec, work, binaries, hashes, timeout):
    regime, task, arm, seed, box = spec
    name = ".".join([regime, task["task_id"], arm, str(seed)])
    raw = work / "raw"
    path = raw / (name + ".pdbqt")
    log = raw / (name + ".log")
    receipt = raw / (name + ".json")
    flags = [] if regime == "native" else list(panel_run.NOMINAL)
    if regime == "affinity":
        flags[1] = "2"
    if arm in ("halton", "iid"):
        flags += ["--absolute_starts", arm]
    if arm not in ("official", "parent"):
        flags += ["--search_counters"]
    args = ["--receptor", task["receptor"], "--ligand", task["ligand"], *box, "--seed", str(seed),
            "--cpu", "1", *flags, "--out", "../raw/" + path.name]
    input_hashes = {task[k]: sha(work / "inputs" / task[k]) for k in ("receptor", "ligand", "reference") if k in task}
    if "--config" in box:
        input_hashes[box[1]] = sha(work / "inputs" / box[1])
    fixed = dict(task=task, arm=arm, regime=regime, seed=seed, argv=args,
                 binary_sha256=hashes[arm], inputs=input_hashes, timeout_s=timeout)
    if receipt.exists():
        old = json.loads(receipt.read_text())
        if (all(old[k] == v for k, v in fixed.items()) and old["log_sha256"] == sha(log)
                and old["pose_sha256"] == (sha(path) if path.exists() else None)):
            return
        raise ValueError("Mismatched existing job " + name)
    begin = time.monotonic()
    with log.open("wb") as stream:
        proc = subprocess.Popen([binaries[arm], *args], cwd=work / "inputs", stdout=stream, stderr=subprocess.STDOUT)
        timer = threading.Timer(timeout, proc.kill)
        timer.start()
        try:
            _, status, usage = os.wait4(proc.pid, 0)
            proc.returncode = os.waitstatus_to_exitcode(status)
        finally:
            timer.cancel()
    elapsed = time.monotonic() - begin
    output = path.read_text() if path.exists() else ""
    complete = output.startswith("MODEL 1\n") and output.endswith("ENDMDL\n")
    text = log.read_text()
    counts = {k: list(map(int, re.findall(r"\b" + k + r"=(\d+)", text)))
              for k in ("hunt_evals", "second_evals", "explicit_evals")}
    status = ("ok" if complete else "empty") if proc.returncode == 0 else (
        "timeout" if proc.returncode == -9 and elapsed >= timeout else "failed")
    result = dict(**fixed, status=status, exit_code=proc.returncode, wall_s=elapsed,
                  cpu_s=usage.ru_utime + usage.ru_stime, peak_rss_kib=usage.ru_maxrss,
                  counters={k: sum(v) if v else None for k, v in counts.items()},
                  log_sha256=sha(log), pose_sha256=sha(path) if path.exists() else None)
    receipt.write_text(json.dumps(result, sort_keys=True) + "\n")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("controls", type=Path, help="JSON mapping source names to executable paths")
    p.add_argument("candidate", type=Path)
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--regime", choices=["nominal", "native", "affinity"], nargs="+",
                   default=["nominal", "native", "affinity"])
    p.add_argument("--timeout", type=int, default=900)
    args = p.parse_args()
    binaries = {k: Path(v).resolve() for k, v in json.loads(args.controls.read_text()).items() if k in ARMS}
    binaries.update(halton=args.candidate.resolve(), iid=args.candidate.resolve())
    hashes = {k: sha(path) for k, path in binaries.items()}
    for row in panel_run.rows(D100 / "engine_lock.csv"):
        if row["engine"] in hashes and row["elf_sha256"] != hashes[row["engine"]]:
            raise ValueError("Unverified control ELF")
    work = args.work.resolve()
    tasks = prepare(work)
    (work / "raw").mkdir(exist_ok=True)
    with ThreadPoolExecutor(args.jobs) as pool:
        list(pool.map(lambda job: launch(job, work, binaries, hashes, args.timeout),
                      (s for s in schedule(tasks) if s[0] in args.regime)))


if __name__ == "__main__":
    main()
