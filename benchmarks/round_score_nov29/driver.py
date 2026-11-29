"""Run direct-score translation relief in both receptor fields on every frozen coordinate."""

import argparse
import importlib.util
import math
import re
import resource
import tarfile
import time
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "receptor_pair_audit"
# Historical replay imports a different run.py by name. Give the crossover module
# a distinct module identity so both legacy modules are available simultaneously.
spec = importlib.util.spec_from_file_location("receptor_crossover", PRIOR / "run.py")
crossover = importlib.util.module_from_spec(spec)
spec.loader.exec_module(crossover)
from common import digest, read, save, write
from structure import coordinates, replay

prepare, execute = crossover.prepare, crossover.execute


def summarize(rows, out):
    indexed = {(x["query"], x["receiver"], x["field"], x["id"]): x for x in rows}
    groups = sorted({(x["target"], x["query"], x["receiver"]) for x in rows})
    pools, crystal, pairs = [], [], []
    for target, q, r in groups:
        valid = {
            f: {
                x["id"]
                for x in rows
                if (x["query"], x["receiver"], x["field"], x["role"], x["status"])
                == (q, r, f, "blind", "ok")
            }
            for f in ("receiver", "cognate")
        }
        common = valid["receiver"] & valid["cognate"]
        for field, field_ids in valid.items():
            for support, ids in (("common", common), ("field", field_ids)):
                lib = [indexed[q, r, field, uid] for uid in sorted(ids)]
                for stage in ("start", "end"):
                    best = min(lib, key=lambda x: (x[stage + "_score"], x["id"]))
                    errs = sorted(x[stage + "_rmsd"] for x in lib)
                    pools.append(
                        {
                            "target": target,
                            "query": q,
                            "receiver": r,
                            "field": field,
                            "support": support,
                            "stage": stage,
                            "n": len(lib),
                            "winner": best["id"],
                            "winner_start_rmsd": best["start_rmsd"],
                            "rmsd": best[stage + "_rmsd"],
                            "oracle": errs[0],
                            "regret": best[stage + "_rmsd"] - errs[0],
                            "winner_score": best[stage + "_score"],
                        }
                    )
        ref = {
            f: next(
                x
                for x in rows
                if (x["query"], x["receiver"], x["field"], x["role"])
                == (q, r, f, "reference")
            )
            for f in valid
        }
        c = {"target": target, "query": q, "receiver": r}
        for stage in ("start", "end"):
            for f in ref:
                c[f + "_" + stage + "_score"] = ref[f][stage + "_score"]
                c[f + "_" + stage + "_rmsd"] = ref[f][stage + "_rmsd"]
            c[stage + "_receiver_minus_cognate"] = (
                ref["receiver"][stage + "_score"] - ref["cognate"][stage + "_score"]
            )
        crystal.append(c)
    for p in read(PRIOR / "results/pairs.csv"):
        if p["arm"] != "native":
            continue
        q, r, f = (p[k] for k in ("query", "receiver", "field"))
        row = {
            k: p[k]
            for k in (
                "target",
                "query",
                "receiver",
                "field",
                "threshold_A",
                "near",
                "competitor",
                "status",
            )
        }
        if p["status"] == "ok":
            near, far = (indexed[q, r, f, p[k]] for k in ("near", "competitor"))
            for stage in ("start", "end"):
                row[stage + "_near_minus_competitor"] = (
                    near[stage + "_score"] - far[stage + "_score"]
                )
                row[stage + "_near_rmsd"] = near[stage + "_rmsd"]
                row[stage + "_competitor_rmsd"] = far[stage + "_rmsd"]
            assert (
                abs(
                    row["start_near_minus_competitor"]
                    - float(p["fixed_near_minus_competitor"])
                )
                < 1e-10
            )
        pairs.append(row)
    write(out / "pools.csv", pools)
    write(out / "crystal.csv", crystal)
    write(out / "pairs.csv", pairs)


def run(probe, cli, work, out):
    start, cpu = time.monotonic(), time.process_time()
    work.mkdir(parents=True, exist_ok=False)
    out.mkdir(parents=True, exist_ok=True)
    _, groups, manifest = prepare(work)
    lookup = {(x["query"], x["receiver"], x["field"], x["id"]): x for x in manifest}
    start_scores = {
        (x["query"], x["receiver"], x["field"], x["id"]): x
        for x in read(PRIOR / "results/scores.csv")
        if x["arm"] == "native"
    }
    refs = {}
    for q, r, reference in replay.experiments("reciprocal", work / "fixtures"):
        for f, coords in (("receiver", reference), ("cognate", q["mapped"])):
            refs[q["pdb"], r["pdb"], f] = (q["serial"], np.array(coords))
    prep = {"cpu_s": time.process_time() - cpu, "wall_s": time.monotonic() - start}
    launches, rows, cli_rows = [], [], []
    check_ids = defaultdict(set)
    for row in read(PRIOR / "results/pairs.csv"):
        if (
            row["target"] == "FABP4"
            and row["arm"] == "native"
            and row["threshold_A"] == "5"
        ):
            check_ids[row["query"], row["receiver"]].update(
                (row["near"], row["competitor"])
            )
    for (q, r), field, receptor, ligand, center, files in groups:
        directory = work / "end" / f"{q}-{r}" / field
        directory.mkdir(parents=True)
        log = directory / "trace.log"
        cmd = [probe, receptor, ligand, *map(str, center), directory, *files]
        receipt = execute(cmd, log)
        launches.append(
            dict(
                query=q,
                receiver=r,
                field=field,
                receptor_sha256=digest(receptor.read_bytes()),
                ligand_sha256=digest(ligand.read_bytes()),
                center=center,
                order=[p.stem for p in files],
                **receipt,
            )
        )
        trials, ends, steps = defaultdict(dict), {}, defaultdict(int)
        for line in log.read_text().splitlines():
            tok = line.split()
            if not tok or tok[0] not in ("E", "F", "A"):
                continue
            i = int(tok[1])
            if tok[0] == "A":
                steps[i] += 1
                continue
            s = tuple(map(int, tok[2:5]))
            value = float(tok[5])
            if tok[0] == "F":
                ends[i] = s, value
            else:
                assert s not in trials[i]
                trials[i][s] = value
        serial, ref = refs[q, r, field]
        for i, p in enumerate(files):
            uid = p.stem
            meta = lookup[q, r, field, uid]
            initial = trials[i][(0, 0, 0)]
            valid = math.isfinite(initial)
            prior = start_scores[q, r, field, uid]
            assert valid == (prior["status"] == "POSE") == (i in ends)
            row = {
                "target": meta["target"],
                "query": q,
                "receiver": r,
                "field": field,
                "role": meta["role"],
                "id": uid,
                "start_sha256": digest(p.read_bytes()),
                "status": "ok" if valid else "start_outside_box",
                "start_rmsd": meta["field_rmsd"],
                "calls": len(trials[i]),
                "outside_box": sum(not math.isfinite(v) for v in trials[i].values()),
                "moves": steps[i],
            }
            rows.append(row)
            if not valid:
                continue
            assert abs(initial - float(prior["fixed"])) < 1e-10
            shift, final = ends[i]
            assert final <= initial and trials[i][shift] == final
            end_file = directory / f"{i}.pdbqt"
            original_xyz, end_xyz = (
                coordinates(p.read_text()),
                coordinates(end_file.read_text()),
            )
            s = np.array(shift) / 1000
            assert all(
                np.linalg.norm(end_xyz[k] - original_xyz[k] - s) < 1e-10
                for k in original_xyz
            )
            x = np.array([end_xyz[k] for k in serial])
            rms = float(np.sqrt(np.square(x - ref).sum(axis=2).mean(axis=1)).min())
            row.update(
                start_score=initial,
                end_score=final,
                end_rmsd=rms,
                shift_x=s[0],
                shift_y=s[1],
                shift_z=s[2],
                shift_length=float(np.linalg.norm(s)),
                end_sha256=digest(end_file.read_bytes()),
            )
            if (q, r) not in check_ids or (
                uid not in check_ids[q, r] and meta["role"] != "reference"
            ):
                continue
            box = [
                item
                for axis, val in zip("xyz", center)
                for item in ("--center_" + axis, str(val), "--size_" + axis, "24")
            ]
            check = [
                cli,
                "--receptor",
                receptor,
                "--ligand",
                ligand,
                "--pose_coordinates",
                end_file,
                "--score_only",
                "--unbound_energy",
                "0",
                "--cpu",
                "1",
                "--seed",
                "85231",
                *box,
            ]
            cli_log = directory / f"{i}.cli"
            measured = execute(check, cli_log)
            value = float(
                re.search(
                    r"Estimated Free Energy of Binding\s*:\s*([-\d.]+)",
                    cli_log.read_text(),
                )[1]
            )
            assert abs(value - final) < 0.000501
            cli_rows.append(
                dict(
                    query=q,
                    receiver=r,
                    field=field,
                    id=uid,
                    role=meta["role"],
                    cli=value,
                    probe=final,
                    **measured,
                )
            )
        (directory / "trial.pdbqt").unlink()
    assert len(rows) == 1300 and len(cli_rows) == 12
    write(out / "poses.csv", rows)
    write(out / "cli.csv", cli_rows)
    summarize(rows, out)
    with tarfile.open(out / "raw.tar.xz", "w:xz", preset=1) as raw:
        raw.add(work / "end", arcname="end")
    save(
        out / "receipts.json",
        {
            "launches": launches,
            "preparation": prep,
            "probe_sha256": digest(probe.read_bytes()),
            "cli_sha256": digest(cli.read_bytes()),
            "energy_requests": sum(x["calls"] for x in rows),
            "admitted_energy_evaluations": sum(
                x["calls"] - x["outside_box"] for x in rows
            ),
            "gradient_evaluations": 0,
            "parent_cpu_s": time.process_time() - cpu,
            "total_wall_s": time.monotonic() - start,
            "parent_peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("probe", "cli", "work", "out"):
        parser.add_argument(arg, type=lambda x: Path(x).resolve())
    run(**vars(parser.parse_args()))
