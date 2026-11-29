"""Confirm native score_only values on every transferred reference and the six BACE1 pairs of receptors."""

import argparse
import json
import os
from pathlib import Path
import re
import subprocess
import time

from common import SCORERS, digest, read, save, write


def run(binary, work, structure_work, affinity_work, results):
    jobs = []
    for r in read(results / "structure/coordinates.csv"):
        if r["role"] == "reference":
            q, rec = r["query"], r["receptor"]
            lig = structure_work / "fixtures" / q / "ligand.pdbqt"
            receptor = structure_work / "fixtures" / rec / "receptor.pdbqt"
            center = json.loads((receptor.parent / "preparation.json").read_text())[
                "center"
            ]
            args = []
            for axis, val in zip("xyz", center):
                args += ["--center_" + axis, str(val), "--size_" + axis, "24"]
            pose = structure_work / "scores" / (q + "-" + rec) / (r["id"] + ".pdbqt")
            jobs.append(
                (
                    "transferred_" + q + "_" + rec,
                    r,
                    lig,
                    receptor,
                    pose,
                    args + ["--unbound_energy", "0"],
                    "fixed",
                )
            )
    for r in read(results / "affinity/first_poses.csv"):
        if r["source"] == "research" and r["assay"] == "CHEMBL2015090":
            rec, compound = r["receptor"], r["compound"]
            prep = affinity_work / "prepared"
            key = rec + "_" + compound
            pose = affinity_work / "scores" / key / (r["id"] + ".pdbqt")
            jobs.append(
                (
                    key + "_" + r["seed"],
                    r,
                    prep / (compound + ".pdbqt"),
                    prep / (rec + ".pdbqt"),
                    pose,
                    ["--config", str(prep / (rec + ".box"))],
                    "self",
                )
            )
    assert len(jobs) == 34
    work.mkdir(parents=True, exist_ok=False)
    outputs = []
    for label, r, lig, receptor, pose, options, term in jobs:
        for scorer in SCORERS:
            cmd = [
                str(binary),
                "--receptor",
                str(receptor),
                "--ligand",
                str(lig),
                "--pose_coordinates",
                str(pose),
                "--score_only",
                "--scoring",
                scorer,
                "--cpu",
                "1",
                "--seed",
                "85231",
                *options,
            ]
            t0 = time.perf_counter()
            log = work / (label + "_" + scorer + ".log")
            with log.open("wb") as stream:
                proc = subprocess.Popen(cmd, stdout=stream, stderr=subprocess.STDOUT)
                _, status, usage = os.wait4(proc.pid, 0)
                proc.returncode = os.waitstatus_to_exitcode(status)
            assert proc.returncode == 0, log.read_text()
            match = re.search(
                r"Estimated Free Energy of Binding\s*:\s*([-\d.]+)", log.read_text()
            )
            observed = float(match[1])
            expected = float(r[scorer + "_" + term])
            delta = abs(observed - expected)
            assert delta <= 0.000501, (label, scorer, delta)
            outputs.append(
                dict(
                    case=label,
                    scorer=scorer,
                    reference=term,
                    id=r["id"],
                    probe=expected,
                    native_cli=observed,
                    absolute_difference=delta,
                    wall_s=time.perf_counter() - t0,
                    cpu_s=usage.ru_utime + usage.ru_stime,
                    peak_rss_kib=usage.ru_maxrss,
                    log_sha256=digest(log.read_bytes()),
                )
            )
    write(results / "cli_crosscheck.csv", outputs)
    save(
        results / "cli_identity.json",
        dict(
            binary_sha256=digest(binary.read_bytes()),
            cases=len(jobs),
            scorer_runs=len(outputs),
            max_abs_difference=max(x["absolute_difference"] for x in outputs),
        ),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("binary", "work", "structure_work", "affinity_work", "results"):
        p.add_argument(k, type=lambda s: Path(s).resolve())
    run(**vars(p.parse_args()))
