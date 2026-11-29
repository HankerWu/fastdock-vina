"""Counterfactual hunts on a coordinate-blind sample of native proposal streams."""

import argparse
import json
import os
from pathlib import Path
import sys
import tarfile
import tempfile
import numpy as np

HERE = Path(__file__).resolve().parent
HISTORY = HERE.parent / "exhaustion_transition"
sys.path.insert(0, str(HISTORY))
from run_panel_traces import panel
from evaluate import references
from pack import unpack

ROLES = ("parent", "prior")
TRACES = HISTORY / "results/traces"


def put(path, data):
    path.write_text(json.dumps(data, indent=2) + "\n")


def native_cell(cell):
    arrays = {
        k: unpack(TRACES, cell, k) for k in ("arms", "conf", "event", "xyz", "energy")
    }
    streams = {}
    for donor in ROLES:
        role = list(arrays["arms"]).index(f"{donor}-{donor}-native")
        for worker in (1, 2, 3):
            steps = {}
            for (a, w, code, n, i, count), energy in zip(
                arrays["event"].T, arrays["energy"], strict=True
            ):
                if a == role and w == worker:
                    steps.setdefault(n, {})[chr(code)] = (i, count, energy)
            indices = np.linspace(0, len(steps) - 1, min(len(steps), 12)).astype(int)
            streams[donor, worker] = [(int(n), steps[n]) for n in indices]
    return arrays, streams


def line(v):
    return " ".join(format(float(x), ".17g") for x in v)


def raw_events(path):
    steps = {}
    for record in path.read_text().splitlines():
        fields = record.split("\t")
        stage, n = fields[:2]
        steps.setdefault(int(n), {})[stage] = fields[2:]
    return steps


def evaluate(spec, folder, arrays, streams, donor, solver):
    _, fixtures, q, r, _, seed, _ = spec
    ref = references(q, r)
    serial = [
        int(l[6:11])
        for l in (fixtures / q["pdb"] / "ligand.pdbqt").read_text().splitlines()
        if l.startswith(("ATOM", "HETATM")) and l[77:].strip() not in ("H", "HD", "HS")
    ]
    order = [serial.index(i) for i in q["serial"]]

    def rms(x):
        p = x.reshape(-1, 3)[order] * 0.001
        return float(np.sqrt(((p - ref) ** 2).sum(axis=2).mean(axis=1).min()))

    rows = []
    for w in (1, 2, 3):
        seq = raw_events(folder / f"trace.{w}")
        selected = streams[donor, w]
        assert len(seq) == len(selected)
        for j, (n, native) in enumerate(selected):
            check = seq[j]
            for stage in ("P", "H"):
                energy, count, conf, xyz = check[stage]
                if stage == "P" or solver == donor:
                    idx, recorded_count, recorded_energy = native[stage]
                    assert np.array_equal(
                        np.fromstring(conf, sep=" "), arrays["conf"][:, idx]
                    )
                    assert np.array_equal(
                        np.fromstring(xyz, dtype=int, sep=" "), arrays["xyz"][:, idx]
                    )
                    assert (
                        int(count) == recorded_count
                        and float(energy) == recorded_energy
                    )
            pre, post = [
                rms(np.fromstring(check[k][3], sep=" ", dtype=int)) for k in ("P", "H")
            ]
            rows.append(
                dict(
                    target=q["target"],
                    query=q["pdb"],
                    receiver=r["pdb"],
                    seed=seed,
                    donor=donor,
                    solver=solver,
                    worker=w,
                    native_step=n,
                    before=pre,
                    after=post,
                    hunt_energy=float(check["H"][0]),
                    hunt_EG=int(check["H"][1]),
                    capture=int(pre > 2 and post <= 2),
                    escape=int(pre <= 2 and post > 2),
                    donor_accepted=int("A" in native),
                    donor_saved=int("S" in native),
                    replay_accepted=int("A" in check),
                    replay_saved=int("S" in check),
                )
            )
    return rows


def identity(s):
    return f"{s[2]['pdb']}-{s[3]['pdb']}-{s[5]}"


def run(bins, work, out):
    out.mkdir(parents=True, exist_ok=False)
    work.mkdir(parents=True, exist_ok=False)
    jobs, rows = [], []
    for solver in ROLES:
        build = json.loads((HISTORY / f"results/{solver}-build.json").read_text())
        assert build["observer"] == panel.digest(bins / f"observe-{solver}/vina")
    with tarfile.open(out / "raw.tar.xz", "w:xz", preset=3) as archive:
        for spec in panel.panel(work / "fixtures"):
            if spec[0] != "reciprocal":
                continue
            cell = identity(spec)
            arrays, streams = native_cell(cell)
            for donor in ROLES:
                dest = work / cell / donor
                dest.mkdir(parents=True)
                for w in (1, 2, 3):
                    selected = streams[donor, w]
                    conf = [line(arrays["conf"][:, s["P"][0]]) for _, s in selected]
                    (dest / f"proposals.{w}").write_text("\n".join(conf) + "\n")
                    # The count-only observer consumes no random words from this dummy tape.
                    (dest / f"tape.{w}").write_text("0 0 0 0\n" * len(selected))
                for solver in ROLES:
                    sub = dest / solver
                    sub.mkdir()
                    os.environ.update(
                        FD_TRANSITION_MODE="count",
                        FD_TRANSITION_TAPE=str(dest / "tape"),
                        FD_UPSTREAM_POINTS=str(dest / "proposals"),
                        FD_HANDOFF_TRACE=str(sub / "trace"),
                    )
                    exe = bins / f"observe-{solver}/vina"
                    role = "parent" if solver == "parent" else "candidate"
                    orig = panel.execute

                    def record(cmd, log, timeout):
                        put(sub / "argv.json", cmd)
                        return orig(cmd, log, timeout)

                    panel.execute = record
                    try:
                        job, _ = panel.dock((role, exe, sub, spec))
                    finally:
                        panel.execute = orig
                    assert job["status"] == "ok", sub
                    jobs.append(dict(cell=cell, donor=donor, solver=solver, **job))
                    rows.extend(evaluate(spec, sub, arrays, streams, donor, solver))
                    for f in sorted(sub.iterdir()):
                        archive.add(
                            f,
                            arcname=f"{cell}/{donor}/{solver}/{f.name}",
                            recursive=False,
                        )
    panel.csvfile(out / "jobs.csv", jobs)
    panel.csvfile(out / "proposals.csv", rows)
    summarize(rows, out)


def summarize(rows, out):
    both = {}
    for r in rows:
        key = tuple(
            r[k] for k in ("target", "query", "receiver", "seed", "donor", "solver")
        )
        both.setdefault(key, []).append(r)
    cells = []
    for k, rs in sorted(both.items()):
        row = dict(zip(("target", "query", "receiver", "seed", "donor", "solver"), k))
        for name in ("before", "after", "hunt_EG", "hunt_energy"):
            vals = [float(r[name]) for r in rs]
            row[name + "_mean"] = float(np.mean(vals))
            row[name + "_min"] = min(vals)
        for name in (
            "capture",
            "escape",
            "donor_accepted",
            "donor_saved",
            "replay_accepted",
            "replay_saved",
        ):
            row[name] = sum(int(r[name]) for r in rs)
        row["near_before"] = sum(float(r["before"]) <= 2 for r in rs)
        row["near_after"] = sum(float(r["after"]) <= 2 for r in rs)
        cells.append(row)
    panel.csvfile(out / "cells.csv", cells)
    summary = []
    for donor in ROLES:
        for solver in ROLES:
            own = [c for c in cells if c["donor"] == donor and c["solver"] == solver]
            s = dict(donor=donor, solver=solver, cells=len(own))
            for name in (
                "before_mean",
                "before_min",
                "after_mean",
                "after_min",
                "hunt_EG_mean",
                "hunt_energy_mean",
            ):
                s[name] = float(np.mean([r[name] for r in own]))
            for name in (
                "near_before",
                "near_after",
                "capture",
                "escape",
                "donor_accepted",
                "donor_saved",
                "replay_accepted",
                "replay_saved",
            ):
                s[name] = sum(r[name] for r in own)
            summary.append(s)
    panel.csvfile(out / "summary.csv", summary)


def verify(out):
    rows = []
    with tempfile.TemporaryDirectory() as temp:
        work = Path(temp)
        with tarfile.open(out / "raw.tar.xz") as archive:
            archive.extractall(work / "raw", filter="data")
        for spec in panel.panel(work / "fixtures"):
            if spec[0] != "reciprocal":
                continue
            cell = identity(spec)
            arrays, streams = native_cell(cell)
            for donor in ROLES:
                for solver in ROLES:
                    rows.extend(
                        evaluate(
                            spec,
                            work / "raw" / cell / donor / solver,
                            arrays,
                            streams,
                            donor,
                            solver,
                        )
                    )
        panel.csvfile(work / "proposals.csv", rows)
        summarize(rows, work)
        for name in ("proposals.csv", "cells.csv", "summary.csv"):
            assert (work / name).read_bytes() == (out / name).read_bytes(), name
    print(
        f"Verified {len(rows)} paired-source hunt records against archived native coordinates."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("run", "verify"))
    parser.add_argument("out", type=lambda x: Path(x).resolve())
    parser.add_argument("paths", nargs="*", type=lambda x: Path(x).resolve())
    args = parser.parse_args()
    if args.action == "run":
        run(*args.paths, args.out)
    else:
        verify(args.out)
