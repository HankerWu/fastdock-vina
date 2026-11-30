"""Real PDBQT input/output for the preregistered secondary stable-engine quench."""

import argparse
import csv
import hashlib
import json
import os
import re
import subprocess
import sys
import tarfile
import time
from pathlib import Path

import numpy as np

from rigid import canonical, csv_out


def inputs(bench, work):
    prep = bench / "retinol_response/prepared"
    data = np.load(prep / "inputs.npz")
    order = json.loads((prep / "preparation.json").read_text())["ligand_order"]
    h = data["heavy"]
    idx = np.argsort(data["id"])[0]
    with tarfile.open(bench / "local_response_round/raw.tar.xz") as f:
        load = lambda p: f.extractfile("./" + p).read()
        template = (
            load("1RBP-3FMZ/input/" + data["id"][idx] + ".pdbqt").decode().splitlines()
        )
        rec = load("fixtures/3FMZ/receptor.pdbqt")
        center = json.loads(load("fixtures/3FMZ/preparation.json"))["center"]
        serials = json.loads(load("fixtures/1RBP/preparation.json"))["serial"]
    index_map = {}
    for line in template:
        if line.startswith("REMARK INDEX MAP "):
            tokens = list(map(int, line.split()[3:]))
            index_map.update(
                {num: order[rd - 1] for rd, num in zip(tokens[::2], tokens[1::2])}
            )
    assert list(h) == [index_map[i] for i in serials]
    assert len(index_map) == 22
    # Verify the complete original heavy atom correspondence before recentering.
    for line in template:
        if line.startswith(("ATOM", "HETATM")) and int(line[6:11]) in serials:
            xyz = [float(line[i : i + 8]) for i in (30, 38, 46)]
            np.testing.assert_allclose(
                data["ligands"][idx, index_map[int(line[6:11])]] * 10,
                xyz,
                atol=2e-5,
                rtol=0,
            )

    def render(co):
        lines = []
        for line in template:
            if line.startswith(
                ("REMARK VINA", "REMARK INTER", "REMARK INTRA", "REMARK UNBOUND")
            ):
                continue
            if line.startswith(("ATOM", "HETATM")):
                xyz = co[index_map[int(line[6:11])]] * 10
                line = line[:30] + "".join(f"{x:8.3f}" for x in xyz) + line[54:]
            lines.append(line)
        return "\n".join(lines) + "\n"

    work.mkdir(parents=True, exist_ok=True)
    (work / "ligand.pdbqt").write_text(
        render(canonical(data["ligands"][idx], h) + np.array(center) * 0.1)
    )
    (work / "receptor.pdbqt").write_bytes(rec)
    (work / "coords.json").write_text(
        json.dumps(
            {"center": center, "serials": serials, "ref_A": data["ref_A"].tolist()},
            indent=2,
        )
        + "\n"
    )
    return render, center


def run(a):
    render, center = inputs(a.benchmarks, a.shared)
    if a.inputs_only:
        return
    sys.path.insert(0, str(a.benchmarks / "optimizer_transition_audit"))
    from measure import errors

    evaluation = json.loads((a.shared / "coords.json").read_text())
    ar = np.load(a.results / "coordinates.npz")["xyz_nm"]
    with (a.results / "poses.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    heavy = np.load(a.benchmarks / "retinol_response/prepared/inputs.npz")["heavy"]
    feasible = (
        np.max(abs(np.round(ar[:, heavy, :] * 10, 3) - center), axis=(1, 2)) <= 12.0001
    )

    square = [arg for axis in "xyz" for arg in ("--size_" + axis, "24")]
    origin = [
        arg
        for axis, num in zip("xyz", center)
        for arg in ("--center_" + axis, str(num))
    ]
    a.out.mkdir(parents=True, exist_ok=True)
    raw = a.out / "raw"
    raw.mkdir(exist_ok=True)
    engine = Path(json.loads(a.binaries.read_text())["stable"])
    records = []
    for key in sorted({(p["seed"], p["arm"]) for p in rows}):
        group = [p for p in rows if (p["seed"], p["arm"]) == key]
        ordered = enumerate(sorted(group, key=lambda p: float(p["coarse_kJ_mol"])), 1)
        chosen = [
            (rank, p) for rank, p in ordered if not a.feasible or feasible[int(p["id"])]
        ]
        for rank, p in chosen[:9]:
            uid = int(p["id"])
            trial = raw / f"{uid:04d}"
            trial.mkdir(exist_ok=True)
            lig = trial / "ligand.pdbqt"
            lig.write_text(render(ar[uid]))
            work = Path(os.path.relpath(a.shared / "receptor.pdbqt", trial))
            cmd = [
                str(engine),
                "--receptor",
                str(work),
                "--ligand",
                "ligand.pdbqt",
                "--local_only",
                "--cpu",
                "1",
                "--seed",
                p["seed"],
                *origin,
                *square,
                "--out",
                "pose.pdbqt",
            ]
            start = time.perf_counter()
            with (trial / "run.log").open("w") as log:
                proc = subprocess.Popen(
                    cmd, cwd=trial, stdout=log, stderr=subprocess.STDOUT
                )
                _, status, usage = os.wait4(proc.pid, 0)
                proc.returncode = os.waitstatus_to_exitcode(status)
            elapsed = time.perf_counter() - start
            e, rms = None, None
            if proc.returncode == 0:
                s = (trial / "pose.pdbqt").read_text()
                log = (trial / "run.log").read_text()
                terms = re.findall(
                    r"^\([12]\) Final [^:]+:\s*([-+0-9.eE]+)", log, re.MULTILINE
                )
                assert len(terms) == 2
                e = sum(map(float, terms))
                rms = errors(
                    s if "ENDMDL" in s else s + "\nENDMDL",
                    evaluation["serials"],
                    np.array(evaluation["ref_A"]),
                )[0]
            records.append(
                {
                    "id": uid,
                    "seed": p["seed"],
                    "arm": p["arm"],
                    "start_rank": rank,
                    "returncode": proc.returncode,
                    "energy_kcal_mol": e,
                    "sym_rmsd_A": rms,
                    "wall_s": elapsed,
                    "cpu_s": usage.ru_utime + usage.ru_stime,
                    "peak_rss_KiB": usage.ru_maxrss,
                }
            )
    csv_out(a.out / "poses.csv", records)
    (a.out / "binary.json").write_text(
        json.dumps(
            {"stable_sha256": hashlib.sha256(engine.read_bytes()).hexdigest()}, indent=2
        )
        + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("benchmarks", type=Path)
    p.add_argument("shared", type=Path)
    p.add_argument("--inputs-only", action="store_true")
    p.add_argument(
        "--feasible",
        action="store_true",
        help="Select the first nine in-box PDBQT poses in the fixed coarse ranking",
    )
    p.add_argument("--binaries", type=Path)
    p.add_argument("--results", type=Path, default=Path("results"))
    p.add_argument("--out", type=Path, default=Path("quench"))
    run(p.parse_args())
