"""Rebuild the first-divergence ESR1 crossover and common-input controls, or verify the archive."""
import argparse
import hashlib
import json
import lzma
import os
from pathlib import Path
import re
import sys
import tarfile
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
sys.path.insert(0, str(BENCH / "stage_local_structure"))
from external import structures, run_panel
sys.path.insert(0, str(BENCH / "bfgs_source_replay"))
from analyze import native

FREE = BENCH / "proposal_fork/free"
CASE = "1QKT-1X7R-85231"
ARMS = {"old": "stable", "current": "last_trial"}


def pack(data):
    return lzma.compress(data, preset=3)


def unpack(path):
    return lzma.decompress(path.read_bytes())


def serialize(data):
    return json.dumps(data, indent=2, allow_nan=False) + "\n"


def check_table(rows, path, live):
    if live:
        path.write_text(serialize(rows))
    else:
        assert path.read_text() == serialize(rows), path


def native_bytes(path, data):
    path.write_bytes(data)
    return native(path)[0]


def split_at(a, b, phase):
    def key(event):
        if phase == "A":
            return bool(event["A"])
        if phase == "P":
            return event["P"][0][3]  # Only the conformation is consumed on entry.
        return event[phase][0][2:4]

    return next((i for i, (x, y) in enumerate(zip(a, b)) if key(x) != key(y)), None)


def egrad_counts(log):
    text = log.read_text()
    return {k: sum(map(int, re.findall(r"\b" + k + r"=(\d+)", text)))
            for k in ("hunt_evals", "second_evals", "explicit_evals")}


def execute(out, work, binary, args, label, current, event_steps=None, bank=None):
    path = work / (label + ".trace")
    pose = work / (label + ".pdbqt")
    for key in ("FD_GATE_CURRENT", "FD_GATE_SWAP", "FD_BFGS_SHADOW"):
        os.environ.pop(key, None)
    env = {"FD_BFGS_TRACE": str(path)}
    if current:
        env["FD_GATE_CURRENT"] = "1"
    if event_steps is not None:
        env["FD_GATE_SWAP"] = " ".join(map(str, event_steps))
    if bank is not None:
        env["FD_BFGS_SHADOW"] = str(bank)
    os.environ.update(env)
    cmd = [str(binary), *args, "--out", str(pose), "--search_counters"]
    resources = run_panel.execute(cmd, out / (label + ".log"), 180)
    if resources["status"] != "ok":
        raise RuntimeError((label, resources))
    receipt = dict(label=label, binary=run_panel.digest(binary), argv=cmd, env=env,
                   trace_sha256=run_panel.digest(path), **resources)
    if bank:
        receipt["proposals_sha256"] = run_panel.digest(bank)
        (out / (label + ".xz")).write_bytes(pack(path.read_bytes()))
    elif event_steps is not None:
        (out / (label + ".xz")).write_bytes(pack(path.read_bytes()))
        (out / (label + ".pdbqt")).write_bytes(pose.read_bytes())
    if not bank:
        receipt["pose_sha256"] = run_panel.digest(pose)
    return receipt


def main(work, out, binary):
    live = binary is not None
    if live:
        out.mkdir(parents=True, exist_ok=False)
    packed_inputs = BENCH / "stage_local_structure/external/inputs.tar.xz"
    with tarfile.open(packed_inputs) as archive:
        archive.extractall(work, filter="data")
    (query, receiver), omitted = structures(work)
    assert not omitted
    ref = run_panel.replay.reciprocal.reference(query, receiver)
    ligand = work / query["pdb"] / "ligand.pdbqt"
    receptor = work / receiver["pdb"] / "receptor.pdbqt"
    serials = [int(row[6:11]) for row in ligand.read_text().splitlines()
               if row.startswith(("HETATM", "ATOM  ")) and row[77:].strip() not in {"H", "HD", "HS"}]
    order = [serials.index(i) for i in query["serial"]]
    def rms(row):
        xyz = np.fromstring(row[8], dtype=int, sep=" ").reshape(-1, 3)[order] / 1000
        return float(np.sqrt(((xyz[None] - ref) ** 2).sum(-1).mean(-1).min()))

    raw = {arm: unpack(FREE / f"{CASE}-{suffix}.xz") for arm, suffix in ARMS.items()}
    paths = {arm: native_bytes(work / "read.trace", data) for arm, data in raw.items()}
    n = len(paths["current"])
    assert n == len(paths["old"]) == 3
    args = ["--ligand", str(ligand), "--receptor", str(receptor), "--seed", "85231", "--cpu", "1",
            "--exhaustiveness", "3", "--max_evals", "12000", "--num_modes", "9", "--energy_range", "100",
            "--spacing", "0.375"]
    for axis, center in zip("xyz", receiver["center"]):
        args.extend([f"--size_{axis}", "24", f"--center_{axis}", str(center)])
    forks = []
    for tr, (a, b) in enumerate(zip(paths["old"], paths["current"]), 1):
        first = {phase: split_at(a, b, phase) for phase in ("S", "P", "H", "A")}
        i = first["H"]
        assert i is not None and a[i]["S"][0][2:4] == b[i]["S"][0][2:4] and a[i]["P"][0][3] == b[i]["P"][0][3]
        row = dict(trajectory=tr, first_difference=first, source=a[i]["S"][0][2:4], proposal=a[i]["P"][0][3])
        for name, tr_path in (("old", a), ("current", b)):
            h = tr_path[i]["H"][0]
            row[name] = dict(hunt_energy=float(h[2]), hunt_state=h[3], calls=int(h[4]), hunt_A=rms(h),
                             accepted=bool(tr_path[i]["A"]), saved=bool(tr_path[i]["D"]),
                             next_source=tr_path[i+1]["S"][0][2:4], next_accepted=bool(tr_path[i+1]["A"]))
        forks.append(row)
    check_table(forks, out / "forks.json", live)
    switches = [x["first_difference"]["H"] for x in forks]
    receipts = []
    if not live:
        receipts = json.loads((out / "costs.json").read_text())
    def receipt_for(key):
        return next(r for r in receipts if r["label"] == key)
    def run(key, arm, **kwargs):
        if live:
            receipts.append(execute(out, work, binary, args, key, arm == "current", **kwargs))
            (out / "costs.json").write_text(serialize(receipts))
        return receipt_for(key)

    runs, workers, banks = [], [], []
    for arm, suffix in ARMS.items():
        for swap in (False, True):
            key = arm + ("-switch" if swap else "-native")
            rec = run(key, arm, event_steps=switches if swap else None)
            trace = unpack(out / (key + ".xz")) if swap else raw[arm]
            pose = out / (key + ".pdbqt") if swap else FREE / f"{CASE}-{suffix}.pdbqt"
            assert run_panel.digest(pose) == rec["pose_sha256"] and hashlib.sha256(trace).hexdigest() == rec["trace_sha256"]
            trajectories = native_bytes(work / "read.trace", trace)
            values = []
            for tr, traj in enumerate(trajectories):
                i = switches[tr]
                alt = "old" if arm == "current" else "current"
                assert traj[:i] == paths[arm][tr][:i]
                assert traj[i]["H"][0] == paths[alt if swap else arm][tr][i]["H"][0]
                errors = [rms(e["H"][0]) for e in traj]
                acc = [err for err, ev in zip(errors, traj) if ev["A"]]
                saved = [rms(ev["D"][0]) for ev in traj if ev["D"]]
                workers.append(dict(run=key, trajectory=tr+1, proposals=len(traj), min_hunt_A=min(errors),
                                    near_hunt=sum(x<=2 for x in errors), first_near=next((s for s,x in enumerate(errors) if x<=2), None),
                                    near_accepted=sum(x<=2 for x in acc), near_saved=sum(x<=2 for x in saved),
                                    next_source_matches_opposite=(traj[i+1]["S"][0][2:4] == paths[alt][tr][i+1]["S"][0][2:4]),
                                    first_hunt_different_from_opposite=split_at(traj, paths[alt][tr], "H")))
                values.extend(errors)
            ranks = run_panel.replay.reciprocal.measure(pose, query["serial"], ref)
            runs.append(dict(run=key, proposals=len(values), near_hunt=sum(x<=2 for x in values), min_hunt_A=min(values),
                             Top1_A=ranks[0], Best5_A=min(ranks[:5]), Oracle_A=min(ranks), Regret_A=ranks[0]-min(ranks),
                             rank_rmsd_A=ranks, **egrad_counts(out / (key + ".log"))))

    for driver in ARMS:
        events = [step for path in paths[driver] for step in path]
        proposal = work / (driver + ".inputs")
        proposal.write_text("".join(step["P"][0][3] + "\n" for step in events))
        for arm in ARMS:
            key = f"bank-{driver}-{arm}"
            rec = run(key, arm, bank=proposal)
            trace = unpack(out / (key + ".xz"))
            assert hashlib.sha256(trace).hexdigest() == rec["trace_sha256"]
            assert run_panel.digest(proposal) == rec["proposals_sha256"]
            rows = [r.split("\t") for r in trace.decode().splitlines()]
            assert len(rows) == len(events) and all(int(r[1]) == j for j,r in enumerate(rows))
            if arm == driver:
                assert all(r[2:] == e["H"][0][2:] for r,e in zip(rows, events))
            if driver == "old":
                previous = BENCH / "proposal_fork" / ("raw" if arm == "old" else "rescue")
                name = (CASE + "-stable" + ("-stable" if arm == "old" else "") + ".shadow.xz")
                prior = [r.split("\t") for r in unpack(previous / name).decode().splitlines()]
                assert len(rows) == len(prior)
                assert all(r[:7] == p[:7] and r[8] == p[8] and np.isclose(float(r[7]), float(p[7]), rtol=1e-14, atol=1e-14) for r,p in zip(rows, prior))
            errors = [rms(r) for r in rows]
            banks.append(dict(driver=driver, solver=arm, proposals=len(events), near=sum(x<=2 for x in errors),
                              min_A=min(errors), calls=sum(int(r[4]) for r in rows),
                              exhausted=sum(int(r[5]) for r in rows)))

    for values, name in ((runs, "free"), (workers, "workers"), (banks, "banks")):
        check_table(values, out / (name + ".json"), live)
    identity = {name: run_panel.digest(path) for name,path in
                (("receptor", receptor), ("ligand", ligand), ("inputs_archive", packed_inputs))}
    check_table(identity, out / "inputs.json", live)
    if live:
        (out / "costs.json").write_text(serialize(receipts))
    print(serialize(dict(forks=switches, runs=runs, banks=banks)))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path, nargs="?", default=HERE / "results")
    p.add_argument("--binary", type=Path)
    a = p.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        main(Path(temp), a.out.resolve(), a.binary.resolve() if a.binary else None)
