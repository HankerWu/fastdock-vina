"""Contemporary bare/profile pairing across all five source trees."""

import argparse
from collections import defaultdict
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re
import resource
import tarfile
import time

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "rebaseline_validation/profile"
ROLES = ("official", "parent", "stable", "research", "transition")
COUNTS = ("hunt_evals", "second_evals", "explicit_evals")


def module(name):
    spec = importlib.util.spec_from_file_location(
        "registered_" + name, OLD / (name + ".py")
    )
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


prior = module("run")
panel = prior.run_panel


def reference(role, fixed):
    if role != "transition":
        return prior.expected(role)
    d = {
        (v["query"], v["receiver"]): v
        for v in prior.table(fixed / "cells.csv")
        if v["seed"] == "85231"
        and v["cohort"] == "reciprocal"
        and v["arm"] == "candidate"
    }
    assert len(d) == 10
    return d


def counts(log):
    hunt = re.findall(
        r"Search trajectory: .*?hunt_evals=(\d+).*?second_evals=(\d+)", log
    )
    assert len(hunt) == 3
    ref = re.search(r"Search counters: .*?explicit_evals=(\d+)", log)
    return [sum(int(h) for h, s in hunt), sum(int(s) for h, s in hunt), int(ref[1])]


def run(work, out, obs, stock, previous, candidate, fixed, core):
    os.sched_setaffinity(0, {core})
    raw = work / "raw"
    raw.mkdir(parents=True)
    out.mkdir(parents=True, exist_ok=True)
    start, cpu = time.perf_counter(), time.process_time()
    cases = []
    for case in panel.panel(work / "fixtures"):
        if case[0] == "cognate":
            break
        if case[0] == "reciprocal" and case[5] == 85231:
            cases.append(case)
    prep = dict(
        wall_s=time.perf_counter() - start,
        cpu_s=time.process_time() - cpu,
        parent_peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        scope="archived input extraction, both panel hashes and reciprocal reference generation",
    )
    bare = {r: stock / r / "vina" for r in ROLES[:3]}
    bare.update(research=previous, transition=candidate)
    specs = {r: json.loads((obs / r / "build.json").read_text()) for r in ROLES}
    refs = {r: reference(r, fixed) for r in ROLES}
    for role in ROLES:
        assert specs[role]["bare_binary_sha256"] == panel.digest(bare[role])
        assert specs[role]["binary_sha256"] == panel.digest(obs / role / "vina")
    rows = []
    for n, (_, inputs, q, r, ref, seed, cap) in enumerate(cases):
        for j, role in enumerate(ROLES if n % 2 == 0 else ROLES[::-1]):
            cell = refs[role][q["pdb"], r["pdb"]]
            expected = [int(cell[k]) for k in COUNTS]
            key = f"{role}-{q['pdb']}-{r['pdb']}"
            row = dict(
                key=key,
                role=role,
                query=q["pdb"],
                receiver=r["pdb"],
                seed=seed,
                counts=expected,
                archive_sha256=cell["pool_sha256"],
                input_sha256={
                    "ligand": panel.digest(inputs / q["pdb"] / "ligand.pdbqt"),
                    "receptor": panel.digest(inputs / r["pdb"] / "receptor.pdbqt"),
                },
            )
            for kind in (
                ("bare", "profile") if (n + j) % 2 == 0 else ("profile", "bare")
            ):
                binary = bare[role] if kind == "bare" else obs / role / "vina"
                outpose = raw / (key + "-" + kind + ".pdbqt")
                log = outpose.with_suffix(".log")
                cmd = [
                    str(binary),
                    "--ligand",
                    str(inputs / q["pdb"] / "ligand.pdbqt"),
                    "--receptor",
                    str(inputs / r["pdb"] / "receptor.pdbqt"),
                    "--out",
                    str(outpose),
                    "--cpu",
                    "1",
                    "--seed",
                    str(seed),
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
                for a, v in zip("xyz", r["center"]):
                    cmd += ["--size_" + a, "24", "--center_" + a, str(v)]
                if role not in ROLES[:2]:
                    cmd += ["--search_counters"]
                stats = prior.measure(cmd, log)
                assert panel.digest(outpose) == cell["pool_sha256"]
                if role not in ROLES[:2]:
                    assert counts(log.read_text()) == expected
                row[kind] = dict(
                    **stats,
                    command=cmd,
                    log_sha256=panel.digest(log),
                    pose_sha256=panel.digest(outpose),
                )
            rows.append(row)
    (out / "manifest.json").write_text(
        json.dumps(dict(core=core, preparation=prep, builds=specs, jobs=rows), indent=2)
        + "\n"
    )
    with tarfile.open(out / "raw.tar.xz", "w:xz") as a:
        for f in sorted(raw.iterdir()):
            a.add(f, arcname=f.name)
    tables(out, fixed, write=True)


def tables(out, fixed, write):
    data = json.loads((out / "manifest.json").read_text())
    assert len(data["jobs"]) == 50
    lookup = {r: reference(r, fixed) for r in ROLES}
    stages = []
    aggregates = []
    summaries = []
    with tarfile.open(out / "raw.tar.xz") as a:
        for j in data["jobs"]:
            role, q, r = j["role"], j["query"], j["receiver"]
            ref = lookup[role][q, r]
            assert j["counts"] == [int(ref[k]) for k in COUNTS]
            for kind in ("bare", "profile"):
                key = j["key"] + "-" + kind
                sha = hashlib.sha256(a.extractfile(key + ".pdbqt").read()).hexdigest()
                assert (
                    sha
                    == ref["pool_sha256"]
                    == j["archive_sha256"]
                    == j[kind]["pose_sha256"]
                )
                log = a.extractfile(key + ".log").read()
                assert hashlib.sha256(log).hexdigest() == j[kind]["log_sha256"]
                if role not in ROLES[:2]:
                    assert counts(log.decode()) == j["counts"]
                if kind == "profile":
                    for s in prior.stamps(log.decode()):
                        stages.append(dict(role=role, query=q, receiver=r, **s))
    for role in ROLES:
        vs = [j for j in data["jobs"] if j["role"] == role]
        assert len(vs) == 10
        info = {k: sum(j["counts"][i] for j in vs) for i, k in enumerate(COUNTS)}
        for kind in ("bare", "profile"):
            summaries.append(
                dict(
                    role=role,
                    mode=kind,
                    n=len(vs),
                    **info,
                    cpu_s=sum(j[kind]["process_cpu_s"] for j in vs),
                    wall_s=sum(j[kind]["process_wall_s"] for j in vs),
                    peak_rss_kib=max(j[kind]["wait4_peak_rss_kib"] for j in vs),
                )
            )
        for stage in prior.STAGES:
            subset = [x for x in stages if x["role"] == role and x["stage"] == stage]
            assert len(subset) == 10
            aggregates.append(
                dict(
                    role=role,
                    stage=stage,
                    cpu_s=sum(x["cpu_s"] for x in subset),
                    wall_s=sum(x["wall_s"] for x in subset),
                    peak_boundary_hwm_kib=max(x["end_hwm_kib"] for x in subset),
                )
            )
    for file, vals in [
        ("stages.csv", stages),
        ("summary.csv", aggregates),
        ("processes.csv", summaries),
    ]:
        if write:
            panel.csvfile(out / file, vals)
        else:
            assert prior.table(out / file) == [
                {k: str(v) for k, v in row.items()} for row in vals
            ]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="mode", required=True)
    b = sub.add_parser("build")
    b.add_argument("role", choices=ROLES)
    for n in ("src", "objects", "boost", "out"):
        b.add_argument(n, type=lambda s: Path(s).resolve())
    r = sub.add_parser("run")
    for n in ("work", "out", "obs", "stock", "previous", "candidate", "fixed"):
        r.add_argument(n, type=lambda s: Path(s).resolve())
    r.add_argument("--core", type=int, default=6)
    c = sub.add_parser("check")
    c.add_argument("out", type=Path, default=HERE / "results", nargs="?")
    c.add_argument(
        "fixed",
        type=Path,
        default=HERE.parent / "transition_validation/fixed",
        nargs="?",
    )
    args = vars(p.parse_args())
    mode = args.pop("mode")
    if mode == "check":
        tables(**args, write=False)
        print(
            "50 paired hashes in both modes, 350 phase clocks and three classes of E/G verified."
        )
    elif mode == "build":
        original = module("build")
        original.VERSIONS["transition"] = original.VERSIONS["research"]
        original.build(**args)
    else:
        run(**args)
