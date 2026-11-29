"""Observe native production proposals and evaluate both real gradients on identical starts."""

import argparse
import os
import subprocess
import tarfile
from pathlib import Path

import numpy as np
from maps import HERE, panel, references, identity, raw_events, put, native_cell, line
from evaluate import read


def build(role, source, native, boost, out):
    out.mkdir(parents=True, exist_ok=False)
    lib = source / "src/lib"
    text = (lib / "monte_carlo.cpp").read_text()

    def replace(old, new):
        nonlocal text
        assert text.count(old) == 1, old
        text = text.replace(old, new)

    replace(
        '#include "quasi_newton.h"',
        '#include "quasi_newton.h"\n#include "observer.h"\n#include "tape.h"',
    )
    replace(
        "VINA_U_FOR(step, global_steps)",
        "observer::events events(m); transition_audit::tape tape(generator);\n\tVINA_U_FOR(step, global_steps)",
    )
    replace(
        "if((max_evals > 0) & (evalcount > max_evals))",
        "if(!tape.active(step,max_evals>0 && evalcount>max_evals))",
    )
    replace(
        "candidate.c = tmp.c;",
        "tape.before_mutation(step,generator);\n\t\tcandidate.c = tmp.c;",
    )
    before = (
        "quasi_newton_par(m, p, ig, candidate, g, hunt_cap, evalcount);"
        if role == "parent"
        else "const int before_hunt = evalcount;"
    )
    init = (
        "change derivative(g);"
        if role == "parent"
        else "flv derivative(s.num_degrees_of_freedom());"
    )
    value = "derivative(i)" if role == "parent" else "derivative[i]"
    size = "derivative.num_floats()" if role == "parent" else "derivative.size()"
    replace(
        before,
        f"""events.replace(candidate.c);
        events.emit('P',step,candidate.c,0,0);
        const int begin=evalcount;
        if (std::getenv("FD_UPSTREAM_POINTS")) {{
            {init}
            events.shadow.set(candidate.c);
            fl obj=events.shadow.eval_deriv(p,ig,hunt_cap,derivative);
            events.out << "G\\t" << step << '\\t' << obj;
            for(sz i=0;i<{size};++i) events.out << '\\t' << {value};
            events.out << '\\n';
        }}
        """
        + before,
    )
    a = "if(step == 0 || metropolis_accept(tmp.e, candidate.e, temperature, generator)) {"
    replace(
        a,
        """events.emit('H',step,candidate.c,candidate.e,evalcount-begin);
        tape.before_acceptance(step,generator);
        const bool accepted=step==0 || metropolis_accept(tmp.e,candidate.e,temperature,generator);
        tape.after_acceptance(generator);
        if(accepted) {
            events.out << "A\\t" << step << '\\n';""",
    )
    save = (
        "quasi_newton_par(m, p, ig, tmp, g, authentic_v, evalcount);"
        if role == "parent"
        else "quasi_newton_par(m, p, ig, saved, authentic_v, evalcount);"
    )
    state = "tmp" if role == "parent" else "saved"
    replace(
        save,
        "const int second_start=evalcount;\n"
        + save
        + f"\n events.emit('S',step,{state}.c,{state}.e,evalcount-second_start);",
    )
    cpp = out / "monte_carlo.cpp"
    cpp.write_text(text)
    flags = [
        "c++",
        "-O3",
        "-DNDEBUG",
        "-std=c++14",
        "-pthread",
        "-fvisibility=hidden",
        "-I" + str(lib),
        "-I" + str(boost / "include"),
        "-I" + str(HERE.parent / "exhaustion_transition"),
        "-I" + str(HERE.parent / "optimizer_transition_audit"),
    ]
    obj = out / "monte_carlo.o"
    objects = [
        obj if f.name == obj.name else f for f in sorted((native / "obj").glob("*.o"))
    ]
    assert len(objects) == 18 and obj in objects
    commands = [
        [*flags, "-c", cpp, "-o", obj],
        [
            *flags,
            *objects,
            "-L" + str(boost / "lib"),
            "-Wl,-rpath," + str(boost / "lib"),
            *[
                "-lboost_" + k
                for k in (
                    "system",
                    "thread",
                    "serialization",
                    "filesystem",
                    "program_options",
                )
            ],
            "-o",
            out / "vina",
        ],
    ]
    for cmd in commands:
        subprocess.run(cmd, check=True)
    put(
        out / "build.json",
        dict(
            role=role,
            commands=[list(map(str, c)) for c in commands],
            source=panel.digest(lib / "monte_carlo.cpp"),
            patched=panel.digest(cpp),
            bare=panel.digest(native / "vina"),
            observer=panel.digest(out / "vina"),
        ),
    )


def native_starts(folder, archive, cell):
    result = {}
    for w in (1, 2, 3):
        stream = raw_events(folder / f"trace.{w}")
        indices = np.linspace(0, len(stream) - 1, min(12, len(stream))).astype(int)
        selected = [(int(n), stream[n]) for n in indices]
        result[w] = selected
        fragment = folder / f"selection.{w}.json"
        put(
            fragment,
            dict(
                length=len(stream),
                complete_trace_sha256=panel.digest(folder / f"trace.{w}"),
                selected=selected,
            ),
        )
        archive.add(fragment, arcname=f"{cell}/native/{fragment.name}")
    for f in folder.iterdir():
        if f.suffix in (".pdbqt", ".log") or f.name.startswith("tape."):
            archive.add(f, arcname=f"{cell}/native/{f.name}")
    return result


def run(bins, work, out):
    work.mkdir(parents=True)
    out.mkdir(parents=True)
    frozen = {
        r["key"].removesuffix("-candidate") + "-stable": r
        for r in read(HERE.parent / "fork_structure/fixed/cells.csv")
        if r["arm"] == "candidate"
    }
    previous = {
        (
            r["query"],
            r["receiver"],
            int(r["seed"]),
            r["donor"],
            r["solver"],
            int(r["worker"]),
            int(r["native_step"]),
        ): r
        for r in read(HERE / "maps/proposals.csv")
    }
    rows = []
    jobs = []
    with tarfile.open(out / "raw.tar.xz", "w:xz", preset=3) as archive:
        for spec in panel.panel(work / "fixtures"):
            if spec[0] != "reciprocal":
                continue
            cell = identity(spec)
            _, fixtures, q, r, _, seed, _ = spec
            serial = [
                int(l[6:11])
                for l in (fixtures / q["pdb"] / "ligand.pdbqt").read_text().splitlines()
                if l.startswith(("ATOM", "HETATM"))
                and l[77:].strip() not in ("H", "HD", "HS")
            ]
            order = [serial.index(i) for i in q["serial"]]
            ref = references(q, r)
            native = work / cell / "native"
            native.mkdir(parents=True)
            os.environ.pop("FD_UPSTREAM_POINTS", None)
            os.environ.update(
                FD_HANDOFF_TRACE=str(native / "trace"),
                FD_TRANSITION_MODE="record",
                FD_TRANSITION_TAPE=str(native / "tape"),
            )
            row, _ = panel.dock(("stable", bins / "stable/vina", native, spec))
            assert all(
                str(row[k]) == frozen[row["key"]][k]
                for k in ("pool_sha256", "hunt_evals", "second_evals", "explicit_evals")
            ), cell
            jobs.append(dict(donor="stable", solver="native", **row))
            prod = native_starts(native, archive, cell)
            arrays, streams = native_cell(cell)
            for donor in ("parent", "prior", "stable"):
                dest = work / cell / donor
                dest.mkdir()
                for w in (1, 2, 3):
                    pts = (
                        [s["P"][2] for _, s in prod[w]]
                        if donor == "stable"
                        else [
                            line(arrays["conf"][:, s["P"][0]])
                            for _, s in streams[donor, w]
                        ]
                    )
                    (dest / f"points.{w}").write_text("\n".join(pts) + "\n")
                    (dest / f"tape.{w}").write_text("0 0 0 0\n" * len(pts))
                for solver in ("parent", "stable"):
                    folder = dest / solver
                    folder.mkdir()
                    os.environ.update(
                        FD_HANDOFF_TRACE=str(folder / "trace"),
                        FD_UPSTREAM_POINTS=str(dest / "points"),
                        FD_TRANSITION_MODE="count",
                        FD_TRANSITION_TAPE=str(dest / "tape"),
                    )
                    row, _ = panel.dock((solver, bins / solver / "vina", folder, spec))
                    assert row["status"] == "ok"
                    jobs.append(dict(donor=donor, solver=solver, **row))
                    for f in folder.iterdir():
                        archive.add(f, arcname=f"{cell}/{donor}/{solver}/{f.name}")
                    for w in (1, 2, 3):
                        seq = raw_events(folder / f"trace.{w}")
                        origin = prod[w] if donor == "stable" else streams[donor, w]
                        assert len(seq) == len(origin)
                        for i, (n, src) in enumerate(origin):
                            z = seq[i]
                            coords = [
                                np.fromstring(z[k][3], sep=" ").reshape(-1, 3) * 0.001
                                for k in ("P", "H")
                            ]
                            pre, post = [
                                float(
                                    np.sqrt(
                                        ((xyz[order] - ref) ** 2)
                                        .sum(axis=2)
                                        .mean(axis=1)
                                        .min()
                                    )
                                )
                                for xyz in coords
                            ]
                            if donor == "stable":
                                assert z["P"] == src["P"]
                                if solver == "stable":
                                    assert z["H"] == src["H"]
                            else:
                                orig = previous[
                                    q["pdb"],
                                    r["pdb"],
                                    seed,
                                    donor,
                                    "prior" if solver == "stable" else solver,
                                    w,
                                    n,
                                ]
                                assert (
                                    abs(float(orig["before"]) - pre) < 1e-10
                                    and abs(float(orig["after"]) - post) < 1e-10
                                )
                                assert float(z["H"][0]) == float(
                                    orig["hunt_energy"]
                                ) and int(z["H"][1]) == int(orig["hunt_EG"])
                            g = np.array(z["G"][1:], dtype=float)
                            rows.append(
                                dict(
                                    target=q["target"],
                                    query=q["pdb"],
                                    receiver=r["pdb"],
                                    seed=seed,
                                    donor=donor,
                                    solver=solver,
                                    worker=w,
                                    step=n,
                                    input_rmsd=pre,
                                    hunt_rmsd=post,
                                    hunt_EG=z["H"][1],
                                    input_E=z["G"][0],
                                    hunt_E=z["H"][0],
                                    inside_heavy=int(
                                        np.max(np.abs(coords[0] - r["center"])) <= 12
                                    ),
                                    gradient_norm=np.linalg.norm(g),
                                    donor_A=int("A" in src),
                                    donor_S=int("S" in src),
                                    replay_A=int("A" in z),
                                    replay_S=int("S" in z),
                                )
                            )
    panel.csvfile(out / "points.csv", rows)
    panel.csvfile(out / "jobs.csv", jobs)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="operation", required=True)
    b = sub.add_parser("build")
    b.add_argument("role", choices=("parent", "stable"))
    for k in ("source", "native", "boost", "out"):
        b.add_argument(k, type=lambda x: Path(x).resolve())
    r = sub.add_parser("run")
    for k in ("bins", "work", "out"):
        r.add_argument(k, type=lambda x: Path(x).resolve())
    args = vars(p.parse_args())
    operation = args.pop("operation")
    (build if operation == "build" else run)(**args)
