"""Coordinate authenticated native search on standard Linux x86-64 hosted workers."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from types import SimpleNamespace
import json
import os
import platform
import subprocess
import sys
import tarfile
import time

HERE = Path(__file__).resolve().parent
BASE = HERE.parent.parent
sys.path.insert(0, str(BASE))
import archive_runs
import run
import verify_panel

FIXTURE = "CYP3A4_8SO1_8SO1"
PROFILES = "official,parent,stable,de,blind,scout,early,smooth,smooth_off,bfgs_pre,bfgs"
SHARDS = 32
TIMEOUT = 900


def save(path, obj):
    path.write_text(json.dumps(obj, sort_keys=True, indent=2) + "\n")


def prepare(work):
    data = work / "inputs"
    subprocess.run([sys.executable, BASE / "restore_panel.py", data], check=True)
    directory = work / "bin"
    directory.mkdir(exist_ok=True)
    expected = {r["engine"]: r["elf_sha256"] for r in run.rows(BASE / "engine_lock.csv")}
    registry = json.loads((HERE / "engines.json").read_text())
    bundle = work / "engines.tar.xz"
    with bundle.open("wb") as merged:
        for part in registry["parts"]:
            blob = (HERE / part["file"]).read_bytes()
            if len(blob) != part["size"] or run.digest(blob) != part["sha256"]:
                raise ValueError("Executable archive part mismatch: " + part["file"])
            merged.write(blob)
    if run.sha(bundle) != registry["archive_sha256"]:
        raise ValueError("Wrong reassembled executable archive")
    with tarfile.open(bundle) as src:
        if sorted(src.getnames()) != sorted(set(expected.values()) | {"LICENSE"}):
            raise ValueError("Wrong executable bundle inventory")
        src.extractall(directory, filter="data")
    for digest in set(expected.values()):
        path = directory / digest
        if run.sha(path) != digest:
            raise ValueError("Wrong bundled ELF " + digest)
        path.chmod(0o755)
    paths = {e: str(directory / h) for e, h in expected.items()}
    save(work / "binaries.json", paths)
    # Restore repository-native completed work, including all reported failures.
    stock = work / "stock"
    archive_runs.restore(stock, BASE / "structural/raw/native")
    extension = HERE.parent / "raw"
    if extension.is_dir():
        archive_runs.restore(stock, extension)
    verify_panel.verify(stock, data, None, BASE / "panel/lock.json", BASE / "panel/tasks.csv")
    a = SimpleNamespace(data=data, bins=work / "binaries.json", out=work / "new",
                        timeout=TIMEOUT, engine=PROFILES, lock=BASE / "panel/lock.json",
                        manifest=BASE / "panel/tasks.csv", versions=BASE / "engine_lock.csv")
    tasks, lock, inv = run.load(a)
    a.host.update(provider="github_actions" if os.getenv("GITHUB_ACTIONS")=="true" else "local_smoke",
                  runner_image=os.getenv("ImageOS", ""), image_version=os.getenv("ImageVersion", ""),
                  runner_arch=os.getenv("RUNNER_ARCH",""), run_id=os.getenv("GITHUB_RUN_ID",""),
                  run_attempt=os.getenv("GITHUB_RUN_ATTEMPT",""), commit=os.getenv("GITHUB_SHA",""),
                  reported_cpus=os.cpu_count(), libc=platform.libc_ver())
    libs = subprocess.check_output(["ldd", paths["official"]], text=True)
    a.host["loaded_libraries"] = {p: run.sha(Path(p)) for p in
                                  (line.split(" => ",1)[1].split()[0] for line in libs.splitlines() if " => /" in line)}
    a.host["cpu_flags"] = next((s.partition(":")[2].strip() for s in Path("/proc/cpuinfo").read_text().splitlines()
                                 if s.startswith("flags")), "")
    recs = [json.loads(p.read_text()) for p in stock.glob("jobs/*/*/receipt.json")]
    by_cell = {}
    cases = {t["task_id"]: t for t in tasks}
    for rec in recs:
        task = cases[rec["task_id"]]
        options = ["--cpu", "1", "--seed", str(rec["seed"])]
        for field in ("center_x", "center_y", "center_z", "size_x", "size_y", "size_z"):
            options.extend(["--" + field, str(task[field])])
        options.extend(a.engines[rec["engine"]]["flags"])
        if (rec["regime"] != "native" or rec["options"] != options or
                rec["timeout_s"] != TIMEOUT or rec["protocol_sha256"] != a.protocol_id or
                rec["original_freeze"] != lock):
            raise ValueError("Cached job uses another default recipe: " + rec["key"])
        by_cell[rec["task_id"], rec["engine"], rec["seed"]] = rec
    return a, tasks, lock, inv, by_cell


def native(args, task, engine, seed, lock, inv):
    return run.run_one(task, engine, seed, "native", [], lock, inv, args)


def smoke(a, tasks, lock, inv, old, output, work, jobs):
    case, = (t for t in tasks if t["task_id"] == FIXTURE)
    a.out = work / "smoke"
    rows = []
    def test(engine):
        prior = old[FIXTURE,engine,run.PRIMARY_SEED]
        got = native(a,case,engine,run.PRIMARY_SEED,lock,inv)
        return dict(engine=engine, key=got["key"], prior_key=prior["key"], original=prior["pose_sha256"],
                    observed=got["pose_sha256"], status=got["status"], observed_cpu_s=got["cpu_s"],
                    passed=(prior["status"]==got["status"]=="ok" and prior["key"]==got["key"]
                            and got["pose_sha256"]==prior["pose_sha256"]))
    with ThreadPoolExecutor(jobs) as pool:
        rows.extend(pool.map(test, a.engines))
    save(output/"smoke.json", dict(task=FIXTURE,seed=run.PRIMARY_SEED,host=a.host,rows=rows))
    archive_runs.pack(a.out,output/"smoke_raw")
    if len(rows)!=11 or not all(r["passed"] for r in rows):
        raise RuntimeError("Native smoke mismatch; see archived coordinates, logs and hashes")
    print("All 11 native-default coordinate pools byte-matched the frozen source machine.", flush=True)


def run_shard(a, tasks, lock, inv, old, output, work, index, jobs, minutes):
    if not 0 <= index < SHARDS: raise ValueError("Shard index outside the plan")
    a.out = work / "new"
    a.out.mkdir(exist_ok=True)
    schedule = []
    ordered = sorted(tasks, key=lambda t:run.digest(t["task_id"].encode()))
    repeat = {}
    for task in ordered:
        repeat.setdefault(task["family"],task["task_id"])
    for seed, selected in [(run.PRIMARY_SEED, ordered),(run.REPEAT_SEED,[t for t in ordered if t["task_id"] in repeat.values()])]:
        for task in selected:
            for engine in a.engines:
                schedule.append((task,engine,seed))
    if len(schedule)!=3542: raise ValueError("Unexpected registered schedule")
    chunk = schedule[index::SHARDS]
    existing = [old[(t["task_id"],e,s)] for t,e,s in chunk if (t["task_id"],e,s) in old]
    pending = [(t,e,s) for t,e,s in chunk if (t["task_id"],e,s) not in old]
    end = time.monotonic()+60*minutes
    def launch(job):
        if time.monotonic() >= end: return None
        task, engine, seed = job
        return native(a,task,engine,seed,lock,inv)
    rows=[]
    try:
        with ThreadPoolExecutor(jobs) as pool:
            for row in pool.map(launch,pending):
                if row: rows.append(row)
    finally:
        # Include all immutable receipts even if another job raised an exception or timed out.
        rows=[json.loads(p.read_text()) for p in a.out.glob("jobs/*/*/receipt.json")]
        if rows: archive_runs.pack(a.out,output/"delta")
        save(output/"shard.json",dict(index=index,shards=SHARDS,planned=len(chunk),host=a.host,
                                      existing=[r["key"] for r in existing],added=[r["key"] for r in rows],
                                      pending=len(chunk)-len(existing)-len(rows),status={v:sum(r["status"]==v for r in rows)
                                          for v in sorted({r["status"] for r in rows})}))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("--shard", type=int, help="Run this registered shard after its own smoke test")
    p.add_argument("--jobs", type=int, default=3)
    p.add_argument("--minutes", type=int, default=280, help="Stop starting jobs before the Actions hard timeout")
    args=p.parse_args()
    work=args.work.resolve()
    work.mkdir(parents=True,exist_ok=False)
    output=work/"artifact"
    output.mkdir()
    a,tasks,lock,inv,old=prepare(work)
    smoke(a,tasks,lock,inv,old,output,work,args.jobs)
    if args.shard is not None:
        run_shard(a,tasks,lock,inv,old,output,work,args.shard,args.jobs,args.minutes)

if __name__ == "__main__":main()
