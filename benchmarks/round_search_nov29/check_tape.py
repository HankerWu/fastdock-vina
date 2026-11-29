"""Verify fixed absolute-coordinate equivalence and quantify search-stage geometry at fixed RNG."""

import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import sys
import tarfile
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "exhaustion_transition"))
from audit import line, panel, read, references
from pack import unpack

BASE = HERE.parent / "exhaustion_transition/results"
OUT = HERE / "tape"


def arrays(where, cell):
    return {
        name: unpack(where, cell, name)
        for name in ("event", "energy", "arms", "conf", "xyz", "trace_sha256")
    }


def streams(a, role):
    arm = list(a["arms"]).index(role)
    sig = {(r, int(w)): (int(n), h) for r, w, n, h in a["trace_sha256"]}
    result = []
    for w in (1, 2, 3):
        mask = (a["event"][0] == arm) & (a["event"][1] == w)
        steps = defaultdict(dict)
        raw = hashlib.sha256()
        size = 0
        for (_, _, c, s, i, n), e in zip(
            a["event"][:, mask].T, a["energy"][mask], strict=True
        ):
            k = chr(c)
            if k == "A":
                payload = b""
            else:
                payload = (
                    f"\t{e:.17g}\t{n}\t{line(a['conf'][:, i])}\t "
                    + " ".join(str(x) for x in a["xyz"][:, i])
                ).encode()
            steps[s][k] = (i, hashlib.sha256(payload).digest(), n)
            text = f"{k}\t{s}".encode() + payload + b"\n"
            raw.update(text)
            size += len(text)
        assert (size, raw.hexdigest()) == sig[role, w]
        result.append(steps)
    return result


def check(out):
    out.mkdir(parents=True, exist_ok=True)
    metrics = []
    fork = []
    new = read(OUT / "cells.csv")
    baseline = read(BASE / "cells.csv")
    ranks = defaultdict(list)
    for r in read(OUT / "ranks.csv"):
        ranks[r["experiment"], r["key"]].append(r)
    max_error = 0
    ranks_checked = 0
    with TemporaryDirectory() as d:
        specs = [s for s in panel.panel(Path(d)) if s[0] == "reciprocal"]
        absolute = {
            (r["cell"], r["role"], int(r["worker"])): r
            for r in read(OUT / "absolute.csv")
        }
        assert len(absolute) == 120
        for _, fixtures, q, r, _, seed, _ in specs:
            cell = f"{q['pdb']}-{r['pdb']}-{seed}"

            def byrole(rows):
                return {
                    v["experiment"]: v
                    for v in rows
                    if v["query"] == q["pdb"]
                    and v["receiver"] == r["pdb"]
                    and int(v["seed"]) == seed
                }

            y = byrole(new)
            base = byrole(baseline)
            z = arrays(BASE / "traces", cell)
            a = arrays(OUT / "traces", cell)
            donor = streams(z, "prior-parent-schedule")
            reference = references(q, r)
            ids = [
                int(l[6:11])
                for l in (fixtures / q["pdb"] / "ligand.pdbqt").read_text().splitlines()
                if l.startswith(("ATOM  ", "HETATM"))
                and l[77:].strip() not in ("H", "HD", "HS")
            ]
            order = [ids.index(i) for i in q["serial"]]
            xyz = a["xyz"].T.reshape(-1, len(ids), 3)[:, order, :] * 0.001
            rms = np.sqrt(
                np.minimum.reduce(
                    [((xyz - ref) ** 2).sum(axis=2).mean(axis=1) for ref in reference]
                )
            )
            abs_hash = {
                int(w): str(h)
                for role, w, n, h in z["trace_sha256"]
                if role == "prior-parent-absolute"
            }
            for role in ("internal", "rigid"):
                schedule = role + "-parent-schedule"
                fixed = role + "-parent-absolute"
                with (
                    tarfile.open(OUT / (cell + ".absolute.tar.xz")) as tar,
                    tarfile.open(OUT / "traces" / (cell + ".cli.tar.xz")) as native,
                ):
                    for arc, exp, path in [
                        (tar, fixed, role),
                        (native, schedule, schedule),
                    ]:
                        row = y[exp]
                        prefix = path + "/" + row["key"]
                        pdb = arc.extractfile(prefix + ".pdbqt").read()
                        assert hashlib.sha256(pdb).hexdigest() == row["pool_sha256"]
                        assert arc.extractfile(prefix + ".log").read()
                        rr = ranks[exp, row["key"]]
                        poses = []
                        for m in pdb.decode().split("ENDMDL"):
                            coords = {
                                int(l[6:11]): [
                                    float(l[k : k + 8]) for k in (30, 38, 46)
                                ]
                                for l in m.splitlines()
                                if l.startswith(("ATOM  ", "HETATM"))
                            }
                            if coords:
                                p = np.array([coords[i] for i in q["serial"]])
                                value = np.sqrt(
                                    ((reference - p) ** 2).sum(axis=2).mean(axis=1)
                                ).min()
                                score = float(
                                    next(
                                        l
                                        for l in m.splitlines()
                                        if l.startswith("REMARK VINA RESULT:")
                                    ).split()[3]
                                )
                                assert score == float(rr[len(poses)]["score"])
                                max_error = max(
                                    max_error,
                                    abs(value - float(rr[len(poses)]["rmsd"])),
                                )
                                poses.append(value)
                        assert len(poses) == len(rr)
                        ranks_checked += len(rr)
                        max_error = max(
                            max_error,
                            *(
                                abs(v - float(row[k]))
                                for v, k in zip(
                                    (
                                        poses[0],
                                        min(poses[:5]),
                                        min(poses),
                                        poses[0] - min(poses),
                                    ),
                                    ("first", "best5", "best", "regret"),
                                )
                            ),
                        )
                for k in (
                    "pool_sha256",
                    "hunt_evals",
                    "second_evals",
                    "explicit_evals",
                ):
                    assert y[fixed][k] == base["prior-parent-absolute"][k]
                stage = defaultdict(list)
                for worker, (old, trial) in enumerate(
                    zip(donor, streams(a, schedule), strict=True), 1
                ):
                    info = absolute[cell, role, worker]
                    assert (
                        info["sha256"] == info["reference"] == abs_hash[worker]
                        and info["same"] == "True"
                    )
                    assert len(old) == len(trial)
                    first = next(
                        (
                            i
                            for i in range(len(old))
                            if old[i]["P"][1] != trial[i]["P"][1]
                        ),
                        None,
                    )
                    for i in range(len(old) if first is None else first):
                        assert {k: v[1] for k, v in old[i].items()} == {
                            k: v[1] for k, v in trial[i].items()
                        }
                    fork.append(
                        dict(
                            cell=cell,
                            role=role,
                            worker=worker,
                            first_different_proposal=first,
                            total_steps=len(old),
                        )
                    )
                    for events in trial.values():
                        for k, (idx, h, count) in events.items():
                            stage[k].append(rms[events["H"][0] if k == "A" else idx])
                metrics.append(
                    dict(
                        cell=cell,
                        arm=role,
                        target=q["target"],
                        **{k + "_min": min(stage[k]) for k in ("P", "H", "A", "S")},
                        top1=y[schedule]["first"],
                        oracle=y[schedule]["best"],
                    )
                )
    assert max_error < 1e-9
    panel.csvfile(out / "stages.csv", metrics)
    panel.csvfile(out / "forks.csv", fork)
    (out / "verification.json").write_text(
        json.dumps(
            dict(
                matched_cells=len(new),
                absolute_worker_paths=len(absolute),
                matched_schedule_worker_paths=len(fork),
                ranks_checked=ranks_checked,
                max_rmsd_error_A=max_error,
            ),
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    if p.parse_args().write:
        check(OUT / "audit")
    else:
        with TemporaryDirectory() as d:
            dest = Path(d)
            check(dest)
            for f in dest.iterdir():
                assert f.read_bytes() == (OUT / "audit" / f.name).read_bytes(), f.name
        print(
            "Verified matched random streams, coordinate-locked controls, geometry and all new stage archives"
        )
