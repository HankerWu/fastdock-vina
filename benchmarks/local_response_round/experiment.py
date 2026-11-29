"""Rebuild every starting pose and apply the frozen local response treatment."""

import argparse
import importlib.util
from collections import Counter
import os
from pathlib import Path
import resource
import subprocess
import sys
import tarfile
import time

import numpy as np
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
spec = importlib.util.spec_from_file_location(
    "receptor_pair_audit", BENCH / "receptor_pair_audit/run.py"
)
history = importlib.util.module_from_spec(spec)
spec.loader.exec_module(history)
restore, replay = history.restore, history.replay
from common import atom_lines, coordinate_id, digest, read, save

ARMS = ("rigid", "flex", "wet")
SITE_RESIDUES = set(
    "ARG ASN ASP CYS GLN GLU HIS ILE LEU LYS MET PHE SER THR TRP TYR VAL".split()
)


def xyz(line):
    return np.array([float(line[i : i + 8]) for i in (30, 38, 46)])


def timed(command, folder, name):
    start = time.perf_counter()
    with (folder / (name + ".log")).open("w") as log:
        p = subprocess.Popen(
            list(map(str, command)), stdout=log, stderr=subprocess.STDOUT
        )
        _, status, stats = os.wait4(p.pid, 0)
        p.returncode = os.waitstatus_to_exitcode(status)
    save(
        folder / (name + ".json"),
        dict(
            command=list(map(str, command)),
            returncode=p.returncode,
            cpu_s=stats.ru_utime + stats.ru_stime,
            wall_s=time.perf_counter() - start,
            peak_rss_kib=stats.ru_maxrss,
        ),
    )
    if p.returncode:
        raise RuntimeError(f"command failed; inspect {folder}/{name}.log")


def choose_site(chain, meta):
    if meta["target"] == "EPAS1":
        return 337
    candidates = [
        (np.linalg.norm(xyz(l) - meta["center"]), int(l[22:26]))
        for l in atom_lines(chain)
        if l[17:20] in SITE_RESIDUES
        and l[21] == "A"
        and l[76:78].strip() != "H"
        and l[12:16].strip() not in {"N", "CA", "CB", "C", "O", "OXT"}
    ]
    return min(candidates)[1]


def receptor_records(txt):
    return Counter(
        (l[12:16].strip(), l[17:27], tuple(xyz(l)), float(l[70:76]), l[77:].strip())
        for l in atom_lines(txt)
    )


def waters(deposition, meta, receptor):
    tree = cKDTree(
        [xyz(l) for l in atom_lines(receptor) if l.split()[-1] not in {"H", "HD"}]
    )
    # Use the first PDB MODEL when deposits are multiconformer.
    candidates = [
        l
        for l in deposition.split("ENDMDL")[0].splitlines()
        if l.startswith("HETATM")
        and l[17:20] == "HOH"
        and l[12:16].strip() == "O"
        and l[21] == "A"
    ]
    groups = Counter(l[21:27] for l in candidates)
    selected = [
        l
        for l in candidates
        if groups[l[21:27]] == 1
        and l[16] == " "
        and float(l[54:60]) == 1
        and np.linalg.norm(xyz(l) - meta["center"]) <= 12
        and tree.query(xyz(l))[0] >= 2.3
    ]
    pdbqt = []
    for l in selected:
        # Only covalent donor typing uses H; Vina XS does not score their orientation.
        for name, offset, kind in [
            ("O", (0, 0, 0), "OA"),
            ("H1", (0.9572, 0, 0), "HD"),
            ("H2", (-0.2400, 0.9266, 0), "HD"),
        ]:
            coords = xyz(l) + offset
            num = len(pdbqt) + 1 + len(atom_lines(receptor))
            pdbqt.append(
                f"HETATM{num:5} {name:>4} HOH A{l[22:27]}   "
                + "".join(f"{c:8.3f}" for c in coords)
                + "  1.00  0.00    +0.000 "
                + kind
            )
    return "\n".join(pdbqt) + ("\n" if pdbqt else ""), selected


def run(work, binary, official):
    work.mkdir(parents=True, exist_ok=False)
    fx, pools = restore(work)
    labels = read(BENCH / "physical_reference_round/results/poses.csv")
    started = time.monotonic(), time.process_time()
    with tarfile.open(BENCH / "cubic_grid/human_panel/depositions.tar.xz") as dep:
        for q, r, _ in replay.experiments("reciprocal", fx):
            qid, rid = q["pdb"], r["pdb"]
            case = work / (qid + "-" + rid)
            poses = case / "input"
            poses.mkdir(parents=True)
            ids = sorted(
                row["id"]
                for row in labels
                if row["source"] == "historical"
                and (row["query"], row["receiver"]) == (qid, rid)
            )
            for uid in ids:
                block = pools[qid, rid][uid]
                assert coordinate_id(block) == uid
                (poses / (uid + ".pdbqt")).write_text(block)
            manifest = case / "ids.txt"
            manifest.write_text("\n".join(ids) + "\n")
            chain = fx / rid / "chain-A.pdb"
            original = fx / rid / "receptor.pdbqt"
            site = choose_site(chain.read_text(), r)
            split = case / "parts"
            timed(
                [
                    sys.executable,
                    "-m",
                    "meeko.cli.mk_prepare_receptor",
                    "--read_pdb",
                    chain,
                    "-f",
                    f"A:{site}",
                    "-p",
                    split,
                ],
                case,
                "prepare",
            )
            rigid = case / "parts_rigid.pdbqt"
            flex = case / "parts_flex.pdbqt"
            assert receptor_records(rigid.read_text()) + receptor_records(
                flex.read_text()
            ) == receptor_records(original.read_text())
            raw = dep.extractfile("raw/" + rid + ".pdb").read()
            assert digest(raw) == r["pdb_sha256"]
            water, sites = waters(raw.decode(), r, original.read_text())
            wet = case / "wet.pdbqt"
            wet.write_text(rigid.read_text() + water)
            save(
                case / "inputs.json",
                dict(
                    query=qid,
                    receiver=rid,
                    target=q["target"],
                    n=len(ids),
                    site=site,
                    waters=sites,
                    sha256={
                        p.name: digest(p.read_bytes())
                        for p in (original, rigid, flex, wet, manifest, chain)
                    },
                    deposition_sha256=digest(raw),
                ),
            )
            print(qid, rid, len(ids), site, len(sites), flush=True)
            for arm, rec, side in [
                ("rigid", original, None),
                ("flex", rigid, flex),
                ("wet", wet, flex),
            ]:
                dest = case / arm
                dest.mkdir()
                timed(
                    [binary, rec, side or "-", *r["center"], poses, dest, 40, manifest],
                    dest,
                    "batch",
                )
                # Paired bare CLI and batched API at the CLI's own native iteration count.
                one = case / "first.txt"
                one.write_text(ids[0] + "\n")
                cli = dest / "cli"
                cli.mkdir()
                cmd = [
                    official,
                    "--receptor",
                    rec,
                    "--ligand",
                    poses / (ids[0] + ".pdbqt"),
                    "--cpu",
                    "1",
                    "--seed",
                    "59741",
                    "--local_only",
                    "--out",
                    cli / "bare.pdbqt",
                    "--spacing",
                    ".375",
                ]
                for axis, c in zip("xyz", r["center"]):
                    cmd += ["--center_" + axis, str(c), "--size_" + axis, "32"]
                if side:
                    cmd += ["--flex", side]
                timed(cmd, cli, "bare")
                timed(
                    [binary, rec, side or "-", *r["center"], poses, cli, 0, one],
                    cli,
                    "api",
                )
                assert atom_lines((cli / "bare.pdbqt").read_text()) == atom_lines(
                    (cli / (ids[0] + ".pdbqt")).read_text()
                )
            d = (case / "flex/types.tsv").read_text().splitlines()
            w = (case / "wet/types.tsv").read_text().splitlines()
            assert w[: len(d)] == d and all(l.endswith("\t1") for l in w[len(d) :: 3])
    save(
        work / "execution.json",
        dict(
            wall_s=time.monotonic() - started[0],
            controller_cpu_s=time.process_time() - started[1],
            peak_controller_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            binary_sha256=digest(binary.read_bytes()),
            official_sha256=digest(official.read_bytes()),
        ),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for a in ("work", "binary", "official"):
        p.add_argument(a, type=lambda x: Path(x).resolve())
    run(**vars(p.parse_args()))
