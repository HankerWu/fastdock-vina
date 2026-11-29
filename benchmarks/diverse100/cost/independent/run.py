"""Run the preregistered sequential timing experiment and replay all eligibility gates."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import trajectory_match as trial

PANEL = HERE.parents[1]
SEEDS = (880331, 880349)


def write_once(path, value):
    if path.exists():
        if json.loads(path.read_text()) != value:
            raise ValueError(f"Cache identity changed: {path}; use a new work directory")
    else:
        trial.save(path, value)


def host_record(core, reservation):
    boot = hashlib.sha256(Path("/proc/sys/kernel/random/boot_id").read_bytes()).hexdigest()
    siblings_path = Path(f"/sys/devices/system/cpu/cpu{core}/topology/thread_siblings_list")
    siblings = siblings_path.read_text().strip() if siblings_path.exists() else None
    proof = json.loads(reservation.read_text()) if reservation else None
    exclusive = bool(proof and siblings and proof.get("boot_sha256") == boot
                     and proof.get("thread_siblings_list") == siblings
                     and proof.get("exclusive_physical_core") is True
                     and proof.get("logical_cpu") == core and proof.get("scheduler_reservation"))
    if proof and not exclusive:
        raise ValueError("Reservation must identify the current boot, CPU, all SMT siblings and scheduler grant")
    return dict(boot_sha256=boot, logical_cpu=core, thread_siblings_list=siblings,
                exclusive_physical_core=exclusive, reservation=proof,
                proc_cpu_model=next((line.split(":", 1)[1].strip() for line in
                                     Path("/proc/cpuinfo").read_text().splitlines() if line.startswith("model name")), None))


def decisions(path, output, exclusive, old=False):
    confirmation = json.loads(path.read_text())
    rows = []
    for task, strata in confirmation.items():
        for seed, engines in strata.items():
            for engine in trial.ROLES[1:]:
                reference, candidate = engines["official"], engines[engine]
                reasons = []
                row = dict(task=task, seed=seed, comparator=engine, reference="official")
                ratio = None
                if "median" in reference and "median" in candidate:
                    ratio = candidate["median"] / reference["median"]
                    for role, data in (("reference", reference), ("candidate", candidate)):
                        row.update({f"{role}_median_cpu_s": data["median"], f"{role}_spread": data["spread"],
                                    f"{role}_identical": data["identical"]})
                        if not data["identical"]:
                            reasons.append(f"{role}_coordinates")
                        if data["spread"] > 1.25:
                            reasons.append(f"{role}_spread")
                    if not 0.8 <= ratio <= 1.25:
                        reasons.append("median_ratio")
                else:
                    reasons.append("no_discovery_allocation")
                numeric = not reasons
                if not old and not exclusive:
                    reasons.append("physical_core_exclusivity_unverified")
                rows.append(dict(**row, median_ratio=ratio, measured=ratio is not None,
                                 timing_pose_eligible=numeric, eligible=not reasons, reasons="|".join(reasons)))
    with output.open("w") as out:
        w = csv.DictWriter(out, fieldnames=list(dict.fromkeys(k for r in rows for k in r)), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def label_cells(path, exclusive):
    rows = trial.read_csv(path)
    for row in rows:
        timing = row.pop("paired_matched")
        joint = row.pop("three_baselines_matched")
        row.update(timing_pose_matched=timing, three_timing_pose_matched=joint,
                   strict_matched=int(exclusive and timing == "1"),
                   three_strict_matched=int(exclusive and joint == "1"))
    with path.open("w") as stream:
        w = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=("fit", "confirm", "report"))
    p.add_argument("--data", type=Path)
    p.add_argument("--bins", type=Path)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--core", type=int)
    p.add_argument("--reservation", type=Path)
    ctx = p.parse_args()
    ctx.work = ctx.work.resolve()
    ctx.work.mkdir(exist_ok=True, parents=True)
    if ctx.stage == "report":
        decisions(HERE.parent / "trajectory/confirmation.json", ctx.work / "historical_gates.csv", False, old=True)
        decisions(ctx.work / "confirmation.json", ctx.work / "gates.csv",
                  json.loads((ctx.work / "host.json").read_text())["exclusive_physical_core"])
        return
    if ctx.core is None or not ctx.bins or not ctx.data:
        p.error("fit/confirm require --data, --bins, --core")
    os.sched_setaffinity(0, {ctx.core})
    host = host_record(ctx.core, ctx.reservation)
    write_once(ctx.work / "host.json", host)
    ctx.repo = PANEL.parents[1]
    ctx.data = ctx.data.resolve()
    lockfile = PANEL / "panel/lock.json"
    lock = json.loads(lockfile.read_text())
    manifest = PANEL / "panel/tasks.csv"
    ctx.manifest_hash, ctx.freeze_hash = trial.sha(manifest), trial.sha(lockfile)
    if ctx.manifest_hash != lock["manifest_sha256"]:
        raise ValueError("Unregistered manifest")
    ctx.bins = json.loads(ctx.bins.read_text())
    registry = {r["engine"]: r for r in trial.read_csv(PANEL / "engine_lock.csv")}
    ctx.ident = {r: trial.sha(Path(ctx.bins[r])) for r in trial.ROLES}
    for r, elf in ctx.ident.items():
        if elf != registry[r]["elf_sha256"]:
            raise ValueError(f"Unregistered executable: {r}")
    ctx.run_identity = dict(protocol_sha256=trial.sha(HERE / "PROTOCOL.md"),
                            source_registry_sha256=trial.sha(PANEL / "engine_lock.csv"),
                            host_identity_sha256=trial.sha(ctx.work / "host.json"))
    tasks = trial.select(trial.read_csv(manifest))
    for t in tasks:
        t["_core"] = ctx.core
        for key in ("receptor", "ligand", "reference"):
            if trial.sha(ctx.data / t[key]) != lock["inputs"][t[key]]:
                raise ValueError(f"Changed input: {t[key]}")
    write_once(ctx.work / "selection.json", dict(tasks=tasks, engines=ctx.ident, **ctx.run_identity))
    ctx.warm_seed, ctx.fit_seed, ctx.confirm_seeds = 880301, 880307, SEEDS
    if ctx.stage == "fit":
        write_once(ctx.work / "allocations.json", dict(trial.fit(t, ctx) for t in tasks))
    else:
        ctx.choices = json.loads((ctx.work / "allocations.json").read_text())
        results = dict(trial.confirm(t, ctx) for t in tasks)
        trial.save(ctx.work / "confirmation.json", results)
        trial.score(ctx, tasks, results)
        label_cells(ctx.work / "cells.csv", host["exclusive_physical_core"])


if __name__ == "__main__":
    main()
