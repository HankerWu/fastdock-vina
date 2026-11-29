"""Score frozen, rounded coordinates with both locked historical native CLIs."""

import argparse
import csv
from decimal import Decimal
import gzip
import json
from pathlib import Path
import re
import sys
import tarfile
import tempfile

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
sys.path.insert(0, str(BASE))
import affinity_archive
import evaluate_poses as metrics
import run

ARMS = ("bfgs_pre", "bfgs")
SOURCES = ("official", "stable", "de", "blind", "scout", *ARMS)
CASES = ("HTR2B_6DRY_5TVN", "PGR_3ZR7_1SR7")


def locked_files(task, data, job, root):
    for key in ("ligand", "receptor", "reference"):
        if run.sha(data / task[key]) != job[key + "_sha256"]:
            raise ValueError(f"Input changed: {task[key]}")
    if not run.verify_cache(root, job):
        raise ValueError(job["key"])
    return (root / job["pose"]).read_text()


def structural(data, root):
    tasks = {t["task_id"]: t for t in run.rows(BASE / "panel/tasks.csv")}
    jobs = {
        (j["task_id"], j["engine"]): j
        for j in run.rows(root / "runs.jsonl")
        if j["seed"] == 410017 and j["regime"] == "nominal"
    }
    with gzip.open(BASE / "structural/results/ranks.csv.gz", "rt") as src:
        rmsds = {
            (r["task_id"], r["engine"], int(r["rank"])): r["rmsd_A"]
            for r in csv.DictReader(src)
            if r["seed"] == "410017"
            and r["regime"] == "nominal"
            and r["task_id"] in CASES
        }
    for case in CASES:
        k = min(jobs[case, s]["published_n"] for s in SOURCES)
        task = tasks[case]
        for source in SOURCES:
            job = jobs[case, source]
            pool = locked_files(task, data, job, root)
            for rank, model in enumerate(pool.split("ENDMDL\n")[:k], 1):
                descriptor = dict(
                    type="structure",
                    task=case,
                    driver=source,
                    rank=rank,
                    K=k,
                    rmsd_A=rmsds[case, source, rank],
                )
                yield data, task, job, model + "ENDMDL\n", descriptor


def affinity(work):
    for cohort in ("new_panel", "nuclear_extension"):
        panel = BASE / "affinity" / cohort
        data, jobs = (work / cohort / s for s in ("data", "raw"))
        for dest, archive in (
            (data, panel / "inputs.tar.xz"),
            (jobs, panel / "history/raw.tar.xz"),
        ):
            dest.mkdir(parents=True)
            with tarfile.open(archive) as tar:
                tar.extractall(dest, filter="data")
        yield from affinity_inputs(panel, data, jobs)


def affinity_inputs(panel, data, jobs):
    tasks = {
        t["task_id"]: t
        for t in json.loads((panel / "freeze.json").read_text())["tasks"]
    }
    for path in sorted(jobs.glob("jobs/*/*/receipt.json")):
        job = json.loads(path.read_text())
        if job["engine"] not in ARMS:
            continue
        task = tasks[job["task_id"]]
        pool = locked_files(task, data, job, jobs)
        descriptor = dict(
            type="affinity",
            task=task["task_id"],
            driver=job["engine"],
            rank=1,
            target=task["target"],
            assay=task["assay"],
            endpoint=task["endpoint"],
            receptor=task["pdb"],
            compound=task["molecule"],
            value_nM=task["nM"],
        )
        yield data, task, job, pool.split("ENDMDL\n")[0] + "ENDMDL\n", descriptor


def parse(log):
    return {
        key.strip(): value
        for key, value in re.findall(
            r"^([^:\n]+):\s+([-+.0-9]+) \(kcal/mol\)", log, re.M
        )
    }


def score(a, work, *, panels=None, expected_affinity=140):
    engines = {e["engine"]: e for e in run.rows(BASE / "engine_lock.csv")}
    bins = json.loads(a.bins.read_text())
    for arm in ARMS:
        if run.sha(Path(bins[arm])) != engines[arm]["elf_sha256"]:
            raise ValueError(arm)
    raw, rows = [], []
    if panels is None:
        panels = (structural(a.data, a.jobs), affinity(work))
    for inputs in panels:
        for data, task, job, model, desc in inputs:
            if (
                job["source_commit"] != engines[job["engine"]]["commit"]
                or job["elf_sha256"] != engines[job["engine"]]["elf_sha256"]
            ):
                raise ValueError(job["key"])
            pose = work / "single.pdbqt"
            pose.write_text(model)
            native_score = re.search(
                r"^REMARK VINA RESULT:\s+([-+.\d]+)", model, re.M
            ).group(1)
            for arm in ARMS:
                cmd = [
                    bins[arm],
                    "--receptor",
                    data / task["receptor"],
                    "--ligand",
                    data / task["ligand"],
                    "--pose_coordinates",
                    pose,
                    "--score_only",
                    "--cpu",
                    "1",
                    "--seed",
                    str(job["seed"]),
                ]
                for name in ("center", "size"):
                    for axis in "xyz":
                        cmd.extend([f"--{name}_{axis}", str(task[f"{name}_{axis}"])])
                if desc["type"] == "structure":
                    cmd.extend(["--unbound_energy", "0"])
                timing = run.native(cmd, work, 180)
                log = (work / "native.log").read_text()
                raw.append(
                    dict(
                        arguments=[str(x) for x in cmd],
                        receipt_key=job["key"],
                        coordinate_sha256=run.sha(pose),
                        log=log,
                        timing=timing,
                    )
                )
                terms = parse(log)
                main = next(
                    (v for k, v in terms.items() if k.startswith("Estimated Free")),
                    None,
                )
                rows.append(
                    dict(
                        **desc,
                        seed=job["seed"],
                        scorer=arm,
                        native_score=native_score,
                        input_pool=job["pose_sha256"],
                        model_sha256=run.sha(pose),
                        scorer_elf=engines[arm]["elf_sha256"],
                        static_score=main,
                        terms=json.dumps(terms, sort_keys=True),
                        **timing,
                    )
                )
    (a.out / "fixed_logs.jsonl.gz").write_bytes(
        gzip.compress(
            "".join(json.dumps(r, separators=(",", ":")) + "\n" for r in raw).encode(),
            mtime=0,
        )
    )
    score_table = a.out / "scores.csv"
    metrics.write(score_table, rows)
    score_table.with_suffix(".csv.gz").write_bytes(
        gzip.compress(score_table.read_bytes(), mtime=0)
    )
    score_table.unlink()
    if any(r["exit_code"] or r["static_score"] is None for r in rows):
        raise RuntimeError("Incomplete scorer run; see native logs")
    if any(x["terms"] != y["terms"] for x, y in zip(rows[::2], rows[1::2])):
        print("Static prediction rejected")
    assay = [
        dict(**r, engine=r["driver"], score=Decimal(r["static_score"]))
        for r in rows
        if r["type"] == "affinity" and r["scorer"] == ARMS[0]
    ]
    if len(assay) != expected_affinity:
        raise ValueError(len(assay))
    strata, pairs = affinity_archive.analyze(assay)
    metrics.write(a.out / "affinity_strata.csv", strata)
    metrics.write(a.out / "affinity_pairs.csv", pairs)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for opt in ("data", "jobs", "bins", "out"):
        parser.add_argument("--" + opt, required=True, type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        score(args, Path(tmp))
