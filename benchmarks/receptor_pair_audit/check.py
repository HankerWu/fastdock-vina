"""Replay native CLI scores and verify archived raw logs, geometry and paired reductions."""

import argparse
import collections
import csv
import io
import json
from pathlib import Path
import re
import tarfile

from compare import summarize
from run import ARMS, HERE, TERMS, coordinate_id, digest, execute, read, save, write


def offline(directory):
    rows = read(directory / "inputs.csv")
    lookup = {(r["query"], r["receiver"], r["field"], r["id"]): r for r in rows}
    assert len(lookup) == 1300
    scores = {
        (r["query"], r["receiver"], r["field"], r["arm"], r["id"]): r
        for r in read(directory / "scores.csv")
    }
    receipt = json.loads((directory / "receipts.json").read_text())
    observed = set()
    with tarfile.open(directory / "raw.tar.xz") as raw:
        for (q, r, field, i), meta in lookup.items():
            data = raw.extractfile(f"coordinates/{q}-{r}/{field}/{i}.pdbqt").read()
            assert (
                digest(data) == meta["pdbqt_sha256"]
                and coordinate_id(data.decode()) == meta["field_id"]
            )
        for job in receipt["launches"]:
            q, r, field, arm = [job[k] for k in ("query", "receiver", "field", "arm")]
            data = raw.extractfile(f"logs/{q}-{r}/{field}/{arm}.log").read()
            assert digest(data) == job["stdout_sha256"]
            for line in data.decode().splitlines():
                if not line.startswith(("POSE ", "FAILED ")):
                    continue
                status, idx, *vals = line.split()
                uid = job["order"][int(idx)]
                key = q, r, field, arm, uid
                assert key not in observed
                observed.add(key)
                row = scores[key]
                assert row["status"] == status
                if status == "POSE":
                    assert tuple(map(float, vals)) == tuple(
                        float(row[k]) for k in TERMS
                    )
                else:
                    assert float(lookup[q, r, field, uid]["max_axis_excess_A"]) > 0.0001
    assert observed == set(scores) and len(observed) == 7800
    for name, data in summarize(directory).items():
        stream = io.StringIO()
        w = csv.DictWriter(
            stream,
            fieldnames=dict.fromkeys(k for row in data for k in row),
            lineterminator="\n",
        )
        w.writeheader()
        w.writerows(data)
        assert stream.getvalue() == (directory / name).read_text()
    return scores, lookup


def cli(binary, work, rundir, directory, scores, lookup):
    work.mkdir(parents=True, exist_ok=False)
    used = collections.defaultdict(set)
    for r in read(directory / "pairs.csv"):
        if (
            r["target"] == "FABP4"
            and r["arm"] == "native"
            and r["threshold_A"] == "5"
            and r["field"] == "receiver"
        ):
            used[(r["query"], r["receiver"])].update((r["near"], r["competitor"]))
    jobs = []
    for (q, r), ids in sorted(used.items()):
        ids.update(
            i
            for (q1, r1, field, i), v in lookup.items()
            if (q1, r1, field) == (q, r, "receiver") and v["role"] == "reference"
        )
        assert len(ids) == 3
        for field, rec in (("cognate", q), ("receiver", r)):
            fx = rundir / "fixtures"
            center = json.loads((fx / rec / "preparation.json").read_text())["center"]
            box = []
            for axis, val in zip("xyz", center):
                box.extend(["--center_" + axis, str(val), "--size_" + axis, "24"])
            for uid in sorted(ids):
                pose = rundir / "coordinates" / (q + "-" + r) / field / (uid + ".pdbqt")
                assert (
                    digest(pose.read_bytes())
                    == lookup[q, r, field, uid]["pdbqt_sha256"]
                )
                for arm in ARMS:
                    log = work / ("-".join((q, r, field, uid, arm)) + ".log")
                    cmd = [
                        binary,
                        "--receptor",
                        fx / rec / "receptor.pdbqt",
                        "--ligand",
                        fx / q / "ligand.pdbqt",
                        "--score_only",
                        "--scoring",
                        "vina",
                        "--pose_coordinates",
                        pose,
                        "--unbound_energy",
                        "0",
                        "--cpu",
                        "1",
                        "--seed",
                        "85231",
                        *box,
                    ]
                    if arm != "native":
                        cmd.extend(["--weight_" + arm, "0"])
                    stats = execute(cmd, log)
                    energy = float(
                        re.search(
                            r"Estimated Free Energy of Binding\s*:\s*([-\d.]+)",
                            log.read_text(),
                        )[1]
                    )
                    expected = float(scores[q, r, field, arm, uid]["fixed"])
                    assert abs(energy - expected) < 0.000501
                    jobs.append(
                        dict(
                            query=q,
                            receiver=r,
                            field=field,
                            id=uid,
                            arm=arm,
                            cli=energy,
                            probe=expected,
                            **stats,
                        )
                    )
    assert len(jobs) == 72
    write(directory / "cli.csv", jobs)
    with tarfile.open(directory / "cli.tar.xz", "w:xz") as raw:
        for log in sorted(work.glob("*.log")):
            raw.add(log, arcname=log.name)
    save(
        directory / "cli.json",
        dict(
            binary_sha256=digest(binary.read_bytes()),
            runs=len(jobs),
            max_abs_delta=max(abs(r["cli"] - r["probe"]) for r in jobs),
        ),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path, nargs="?", default=HERE / "results")
    p.add_argument(
        "--cli", type=Path, nargs=3, metavar=("VINA", "COORDINATE_WORK", "CLI_WORK")
    )
    a = p.parse_args()
    scores, lookup = offline(a.directory)
    if a.cli:
        binary, rundir, work = (p.resolve() for p in a.cli)
        cli(binary, work, rundir, a.directory, scores, lookup)
    if (a.directory / "cli.csv").exists():
        with tarfile.open(a.directory / "cli.tar.xz") as raw:
            checks = read(a.directory / "cli.csv")
            assert len(checks) == 72
            for c in checks:
                name = (
                    "-".join(c[k] for k in ("query", "receiver", "field", "id", "arm"))
                    + ".log"
                )
                data = raw.extractfile(name).read()
                assert digest(data) == c["stdout_sha256"]
                v = float(
                    re.search(
                        rb"Estimated Free Energy of Binding\s*:\s*([-\d.]+)", data
                    )[1]
                )
                key = tuple(c[k] for k in ("query", "receiver", "field", "arm", "id"))
                assert (
                    v == float(c["cli"])
                    and abs(v - float(scores[key]["fixed"])) < 0.000501
                )
    print(
        f"Verified {len(lookup)} coordinates, {len(scores)} raw interventions, all three paired tables."
    )
