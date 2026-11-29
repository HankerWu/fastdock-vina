"""Calibrate and verify CPU budgets on a fixed development task, without reading accuracy labels."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import statistics
import subprocess
import tarfile
import time

HERE = Path(__file__).resolve().parent
REGISTRY = json.loads((HERE / "versions.json").read_text())
SEEDS = {"fit": 771103, "verify": 771107}
REFERENCE_CAP = 24000
CENTER = (4.56938888888889, 7.666916666666667, 17.542805555555557)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def save(path, obj):
    temp = path.with_suffix(".tmp")
    temp.write_text(json.dumps(obj, indent=2) + "\n")
    temp.replace(path)


def restore_inputs(repo, out):
    manifest = json.loads((repo / "benchmarks/geometry_comparison/upstream/four_versions/inputs.json").read_text())
    archive = repo / manifest["archive"]
    if digest(archive) != manifest["sha256"]:
        raise ValueError("Changed calibration inputs archive")
    out.mkdir(exist_ok=True)
    names = {"receptor": "2NNQ/receptor.pdbqt", "ligand": "3FR2/ligand.pdbqt"}
    with tarfile.open(archive) as tar:
        for what, name in names.items():
            pdb, leaf = name.split("/")
            path = out / (what + ".pdbqt")
            path.write_bytes(tar.extractfile(tar.getmember(name)).read())
            if digest(path) != manifest["inputs"][pdb][leaf]:
                raise ValueError(f"Changed input {name}")


def measure(stage, core, arm, cap, work, binaries):
    binary = Path(binaries[arm]).resolve()
    directory = work / "raw" / stage / f"core-{core}" / f"{arm}-{cap}"
    directory.mkdir(parents=True, exist_ok=True)
    profile = REGISTRY["profiles"][arm]
    args = [str(binary), "--ligand", str(work / "inputs/ligand.pdbqt"),
            "--receptor", str(work / "inputs/receptor.pdbqt"), "--cpu", "1",
            "--exhaustiveness", "1", "--seed", str(SEEDS[stage]), "--max_evals", str(cap),
            "--num_modes", "9", "--energy_range", "100"]
    for axis, value in zip("xyz", CENTER):
        args.extend([f"--center_{axis}", str(value), f"--size_{axis}", "24"])
    args += profile["args"]
    elf = digest(binary)
    times = []
    coordinate_hashes = []
    # The coordinating thread is pinned; OS affinity is inherited by the native subprocess.
    os.sched_setaffinity(0, {core})
    for i in range(3):
        receipt = directory / f"{i}.json"
        pose = directory / f"{i}.pdbqt"
        log = directory / f"{i}.log"
        command = args + ["--out", str(pose)]
        previous = json.loads(receipt.read_text()) if receipt.exists() else {}
        if not (previous.get("command") == command and previous.get("binary_sha256") == elf
                and previous.get("returncode") == 0 and pose.exists() and log.exists()
                and previous["pose_sha256"] == digest(pose) and previous["log_sha256"] == digest(log)):
            pose.unlink(missing_ok=True)
            start = time.monotonic()
            with log.open("w") as stream:
                proc = subprocess.Popen(command, stdout=stream, stderr=subprocess.STDOUT)
                _, status, ru = os.wait4(proc.pid, 0)
                proc.returncode = os.waitstatus_to_exitcode(status)
            previous = dict(command=command, core=core, binary_sha256=elf, returncode=proc.returncode,
                            wall_s=time.monotonic() - start, cpu_s=ru.ru_utime + ru.ru_stime,
                            peak_rss_kib=ru.ru_maxrss, pose_sha256=digest(pose) if pose.exists() else None,
                            log_sha256=digest(log))
            save(receipt, previous)
        if previous["returncode"] or not previous["pose_sha256"]:
            raise RuntimeError(f"Calibration job failed, see {receipt}")
        times.append(previous["cpu_s"])
        coordinate_hashes.append(previous["pose_sha256"])
    return dict(cap=cap, cpu_s=times, median=statistics.median(times), spread=max(times)/min(times),
                identical=len(set(coordinate_hashes)) == 1)


def run_worker(stage, core, arms, work, binaries, frozen):
    results = {}
    ref = measure(stage, core, "official", REFERENCE_CAP, work, binaries)
    for arm in arms:
        if stage == "fit":
            quota = REFERENCE_CAP
            points = []
            while 3000 <= quota <= 384000:
                point = ref if arm == "official" else measure(stage, core, arm, quota, work, binaries)
                points.append(point)
                if not point["identical"]:
                    quota = None
                    break
                if point["median"] == ref["median"]:
                    break
                if len(points) > 1:
                    prev = points[-2]
                    if (prev["median"]-ref["median"])*(point["median"]-ref["median"]) <= 0:
                        quota = round(prev["cap"] + (point["cap"]-prev["cap"])
                                      * (ref["median"]-prev["median"])/(point["median"]-prev["median"]))
                        break
                quota = quota * 2 if point["median"] < ref["median"] else quota // 2
            else:
                quota = None
            results[arm] = dict(cap=quota if ref["identical"] else None, core=core,
                                discovery=points, reference=ref)
        else:
            cap = frozen[arm]["cap"]
            if cap is None:
                results[arm] = dict(cap=None, matched=False, reason="discovery did not bracket target")
                continue
            probe = ref if arm == "official" else measure(stage, core, arm, cap, work, binaries)
            ratio = probe["median"]/ref["median"]
            ok = all(v["identical"] and v["spread"] <= 1.25 for v in (probe, ref)) and 0.8 <= ratio <= 1.25
            results[arm] = dict(cap=cap, core=core, ratio=ratio, matched=ok, probe=probe, reference=ref)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["fit", "verify"])
    parser.add_argument("work", type=Path)
    parser.add_argument("binary_map", type=Path)
    parser.add_argument("--repo", type=Path, default=HERE.parents[1])
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    binaries = json.loads(args.binary_map.read_text())
    names = list(REGISTRY["profiles"])
    cores = sorted(os.sched_getaffinity(0))[-args.workers:]
    if not 1 <= args.workers <= len(cores):
        parser.error("Invalid worker count or CPU affinity")
    frozen_path = work / "caps.json"
    if args.stage == "fit" and frozen_path.exists():
        raise SystemExit("Caps already frozen; choose a fresh work directory to refit.")
    if args.stage == "verify":
        frozen = json.loads(frozen_path.read_text())
        if set(frozen) != set(names):
            raise ValueError("Incomplete cap table")
        cores = sorted({v["core"] for v in frozen.values()})
        groups = [[name for name in names if frozen[name]["core"] == core] for core in cores]
    else:
        frozen = {}
        groups = [names[i::len(cores)] for i in range(len(cores))]
    restore_inputs(args.repo, work / "inputs")
    with ThreadPoolExecutor(max_workers=len(cores)) as pool:
        jobs = [pool.submit(run_worker, args.stage, core, group, work, binaries, frozen)
                for core, group in zip(cores, groups)]
        results = {name: value for job in jobs for name, value in job.result().items()}
    save(frozen_path if args.stage == "fit" else work / "confirmation.json", results)


if __name__ == "__main__":
    main()
