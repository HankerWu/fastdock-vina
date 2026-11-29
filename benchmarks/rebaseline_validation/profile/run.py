"""Capture independent wall/process CPU clocks at native search boundaries."""

import argparse
from collections import defaultdict
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tarfile
import time

HERE = Path(__file__).resolve().parent
BENCH = HERE.parents[1]
FOUR = BENCH / "geometry_comparison/upstream/four_versions"
sys.path.insert(0, str(FOUR))
import run_panel

ROLES = ("official", "parent", "stable", "research")
CUTS = (
    "entry",
    "ligand_loaded",
    "start_mc",
    "end_mc",
    "start_explicit",
    "end_explicit",
    "start_write",
    "end_write",
)
STAGES = (
    "cli_and_inputs",
    "maps_and_hunt_setup",
    "global_mc",
    "pool_filter",
    "explicit_refinement",
    "final_rank_and_reporting",
    "write_poses",
)


def table(p):
    with p.open() as stream:
        return list(csv.DictReader(stream))


def stamps(data):
    rows = []
    for name, wall, cpu, rss in re.findall(
        r"^STAGE (\w+) (\d+) (\d+) (\d+)$", data, re.M
    ):
        rows.append((name, int(wall), int(cpu), int(rss)))
    assert [r[0] for r in rows] == list(CUTS)
    assert all(
        a[1] < b[1] and a[2] < b[2] and a[3] <= b[3] for a, b in zip(rows, rows[1:])
    )
    return [
        dict(
            stage=name,
            wall_s=(b[1] - a[1]) / 1e9,
            cpu_s=(b[2] - a[2]) / 1e9,
            end_hwm_kib=b[3],
        )
        for name, a, b in zip(STAGES, rows, rows[1:])
    ]


def expected(role):
    src, arm = (FOUR / "results", role)
    if role == "stable":
        src, arm = BENCH / "fork_structure/fixed/fixed", "candidate"
    if role == "research":
        src, arm = BENCH / "rebaseline_search/preimage", "candidate"
    out = {
        (r["query"], r["receiver"]): r
        for r in table(src / "cells.csv")
        if r["arm"] == arm and r["cohort"] == "reciprocal" and r["seed"] == "85231"
    }
    assert len(out) == 10
    if role in ("official", "parent"):
        reports = {r["key"]: r for r in table(FOUR / "counter_results/certified.csv")}
        for m in out.values():
            cnt = reports[m["key"]]
            assert (
                cnt["stock_sha256"] == cnt["observer_sha256"] == m["pool_sha256"]
                and cnt["certified"] == "True"
            )
            for field in ("hunt_evals", "second_evals", "explicit_evals"):
                m[field] = cnt[field]
    return out


def measure(args, log):
    start = time.monotonic()
    with log.open("wb") as f:
        p = subprocess.Popen(args, stdout=f, stderr=subprocess.STDOUT)
        _, st, u = os.wait4(p.pid, 0)
        p.returncode = os.waitstatus_to_exitcode(st)
    if p.returncode:
        raise RuntimeError(log.read_text()[-3000:])
    return dict(
        process_wall_s=time.monotonic() - start,
        process_cpu_s=u.ru_utime + u.ru_stime,
        wait4_peak_rss_kib=u.ru_maxrss,
    )


def run(work, out, profile, baselines, research, core):
    os.sched_setaffinity(0, {core})
    raw = work / "raw"
    raw.mkdir(parents=True)
    cases = [
        s
        for s in run_panel.panel(work / "fixtures")
        if s[0] == "reciprocal" and s[5] == 85231
    ]
    out.mkdir(parents=True, exist_ok=True)
    ref = {r: expected(r) for r in ROLES}
    trials, times, builds = {}, [], {}
    for role in ROLES:
        inst = profile / role / "vina"
        orig = baselines / role / "vina" if role != "research" else research
        info = json.loads((profile / role / "build.json").read_text())
        assert (
            run_panel.digest(inst) == info["binary_sha256"]
            and run_panel.digest(orig) == info["bare_binary_sha256"]
        )
        builds[role] = info
    for i, (_, inputs, q, r, ref_xyz, seed, cap) in enumerate(cases):
        for j, role in enumerate(ROLES if i % 2 == 0 else ROLES[::-1]):
            cell = ref[role][q["pdb"], r["pdb"]]
            key = f"{role}-{q['pdb']}-{r['pdb']}"
            runs = {}
            for observed in (False, True) if (i + j) % 2 == 0 else (True, False):
                label = "profile" if observed else "bare"
                binary = (
                    profile / role / "vina"
                    if observed
                    else (baselines / role / "vina" if role != "research" else research)
                )
                pose = raw / (key + "-" + label + ".pdbqt")
                log = pose.with_suffix(".log")
                cmd = [
                    str(binary),
                    "--ligand",
                    str(inputs / q["pdb"] / "ligand.pdbqt"),
                    "--receptor",
                    str(inputs / r["pdb"] / "receptor.pdbqt"),
                    "--out",
                    str(pose),
                    "--cpu",
                    "1",
                    "--seed",
                    str(seed),
                ]
                for axis, v in zip("xyz", r["center"]):
                    cmd += ["--size_" + axis, "24", "--center_" + axis, str(v)]
                cmd += [
                    "--exhaustiveness",
                    "3",
                    "--max_evals",
                    str(cap),
                    "--num_modes",
                    "9",
                    "--energy_range",
                    "100",
                    "--spacing",
                    "0.375",
                ]
                if role in ("stable", "research"):
                    cmd += ["--search_counters"]
                cost = measure(cmd, log)
                sha = run_panel.digest(pose)
                assert sha == cell["pool_sha256"], key
                if observed:
                    for m in stamps(log.read_text()):
                        times.append(
                            dict(
                                key=key,
                                role=role,
                                query=q["pdb"],
                                receiver=r["pdb"],
                                **m,
                            )
                        )
                runs[label] = dict(
                    command=cmd,
                    pose_sha256=sha,
                    log_sha256=run_panel.digest(log),
                    **cost,
                )
            trials[key] = dict(
                query=q["pdb"],
                receiver=r["pdb"],
                role=role,
                seed=seed,
                input_hashes={
                    "ligand": run_panel.digest(inputs / q["pdb"] / "ligand.pdbqt"),
                    "receptor": run_panel.digest(inputs / r["pdb"] / "receptor.pdbqt"),
                },
                archive_sha256=cell["pool_sha256"],
                **{
                    k: int(cell[k])
                    for k in ("hunt_evals", "second_evals", "explicit_evals")
                },
                **runs,
            )
    assert len(times) == 280 and len(trials) == 40
    run_panel.csvfile(out / "stages.csv", times)
    (out / "run_manifest.json").write_text(
        json.dumps(dict(core=core, builds=builds, processes=trials), indent=2) + "\n"
    )
    with tarfile.open(out / "raw.tar.xz", "w:xz") as a:
        for f in sorted(raw.iterdir()):
            a.add(f, arcname=f.name)


def verify(out):
    receipts = json.loads((out / "run_manifest.json").read_text())
    groups = defaultdict(list)
    baselines = {role: expected(role) for role in ROLES}
    identities = json.loads((BENCH / "fork_structure/builds.json").read_text())[
        "versions"
    ]
    identity = {r: identities[r] for r in ("official", "parent")}
    identity["stable"] = identities["candidate"]
    identity["research"] = json.loads(
        (BENCH / "rebaseline_search/rebuild.json").read_text()
    )
    assert len(receipts["processes"]) == 40
    for role, spec in identity.items():
        assert receipts["builds"][role]["bare_binary_sha256"] == spec["binary_sha256"]
    details = {(r["key"], r["stage"]): r for r in table(out / "stages.csv")}
    with tarfile.open(out / "raw.tar.xz") as a:
        for key, r in receipts["processes"].items():
            ref = baselines[r["role"]][r["query"], r["receiver"]]
            assert ref["pool_sha256"] == r["archive_sha256"]
            assert all(
                int(ref[k]) == r[k]
                for k in ("hunt_evals", "second_evals", "explicit_evals")
            )
            for label in ("bare", "profile"):
                root = key + "-" + label
                sha = hashlib.sha256(a.extractfile(root + ".pdbqt").read()).hexdigest()
                assert sha == r[label]["pose_sha256"] == r["archive_sha256"]
                log = a.extractfile(root + ".log").read()
                assert hashlib.sha256(log).hexdigest() == r[label]["log_sha256"]
                if label == "profile":
                    for m in stamps(log.decode()):
                        d = details[key, m["stage"]]
                        for n in ("cpu_s", "wall_s", "end_hwm_kib"):
                            assert float(d[n]) == m[n]
                        groups[r["role"], m["stage"]].append(m)
    summary = []
    for role in ROLES:
        for stage in STAGES:
            gs = groups[role, stage]
            assert len(gs) == 10
            summary.append(
                dict(
                    role=role,
                    stage=stage,
                    n=len(gs),
                    cpu_s=sum(x["cpu_s"] for x in gs),
                    wall_s=sum(x["wall_s"] for x in gs),
                    max_cumulative_hwm_kib=max(x["end_hwm_kib"] for x in gs),
                )
            )
    return summary


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="mode", required=True)
    g = sub.add_parser("run")
    for k in ("work", "out", "profile", "baselines", "research"):
        g.add_argument(k, type=lambda s: Path(s).resolve())
    g.add_argument("--core", type=int, required=True)
    g = sub.add_parser("check")
    g.add_argument("out", type=lambda s: Path(s).resolve())
    x = vars(p.parse_args())
    mode = x.pop("mode")
    if mode == "run":
        run(**x)
        run_panel.csvfile(x["out"] / "summary.csv", verify(x["out"]))
    else:
        vals = verify(x["out"])
        old = table(x["out"] / "summary.csv")
        assert old == [{k: str(v) for k, v in row.items()} for row in vals]
        print(
            "40 bare, 40 instrumented outputs, 280 stages, original clocks and hashes verified."
        )
