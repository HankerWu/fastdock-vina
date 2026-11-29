"""Replay the first registered seed for each eligible prospective cognate with rebuilt CLIs."""

import argparse
import csv
import json
import re
import sys
import tarfile
from pathlib import Path

import numpy as np
from build import BENCH, HERE, ROLES, sha

sys.path.insert(0, str(BENCH / "geometry_comparison/upstream/four_versions"))
from run_panel import LIMIT, execute

SEED = 290311
COGNATES = (("KIF11", "1Q0B"), ("PDE6D", "5ML3"))
COUNTERS = ("hunt_evals", "second_evals", "explicit_evals")


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def run(bins, work, out):
    work.mkdir(parents=True, exist_ok=False)
    raw = work / "raw"
    raw.mkdir()
    out.mkdir(parents=True, exist_ok=True)
    fixtures = work / "fixtures"
    with tarfile.open(HERE.parent / "inputs.tar.xz") as archive:
        archive.extractall(fixtures, filter="data")
    certified = {
        (r["panel"], r["key"]): r for r in read(HERE.parent / "counts/certified.csv")
    }
    records = []
    for family, pdb in COGNATES:
        target = HERE.parent / family
        actual = json.loads((target / "binaries.json").read_text())
        commands = json.loads((target / "commands.json").read_text())
        cells = {c["key"]: c for c in read(target / "cells.csv")}
        case = fixtures / family / pdb
        manifest = json.loads((case.parent / "manifest.json").read_text())
        entry = next(r for r in manifest if r["pdb"] == pdb)
        assert entry["status"] == "ready"
        for name, digest in entry["sha256"].items():
            assert sha((case / name).read_bytes()) == digest
        chemistry = json.loads((case / "metadata.json").read_text())
        with tarfile.open(target / "raw.tar.xz") as prior:
            for role in ROLES:
                key = f"cognate-{pdb}-{pdb}-{SEED}-{role}"
                name = key + ".pdbqt"
                binary = bins / role / "vina"
                assert sha(binary.read_bytes()) == actual[role]
                cmd = commands[key]["argv"].copy()
                assert commands[key]["max_address_bytes"] == LIMIT
                cmd[0] = str(binary)
                for flag, path in (
                    ("--ligand", case / "ligand.pdbqt"),
                    ("--receptor", case / "receptor.pdbqt"),
                    ("--out", raw / name),
                ):
                    cmd[cmd.index(flag) + 1] = str(path)
                (raw / (key + ".argv.json")).write_text(
                    json.dumps(cmd, indent=2) + "\n"
                )
                result = execute(cmd, raw / (key + ".log"), commands[key]["timeout_s"])
                assert result["status"] == "ok"
                pool = (raw / name).read_bytes()
                original = prior.extractfile(name).read()
                digest = sha(pool)
                assert original == pool and digest == cells[key]["pool_sha256"]
                ref = np.array(chemistry["mapped"])
                errors = []
                for mode in pool.decode().split("ENDMDL\n")[:-1]:
                    xyz = {
                        int(l[6:11]): [float(l[k : k + 8]) for k in (30, 38, 46)]
                        for l in mode.splitlines()
                        if l.startswith(("ATOM  ", "HETATM"))
                    }
                    x = np.array([xyz[s] for s in chemistry["serial"]])
                    errors.append(
                        float(
                            np.sqrt(np.square(ref - x).sum(axis=2).mean(axis=1).min())
                        )
                    )
                assert (
                    len(errors) == int(cells[key]["modes"])
                    and abs(errors[0] - float(cells[key]["first"])) < 1e-10
                )
                if role in ("stable", "candidate"):
                    log = (raw / (key + ".log")).read_text()
                    counters = {
                        k: sum(map(int, re.findall(r"\b" + k + r"=(\d+)", log)))
                        for k in COUNTERS
                    }
                    assert all(v == int(cells[key][k]) for k, v in counters.items())
                    source = "native"
                else:
                    obs = certified[family, key]
                    assert (
                        obs["stock_hash"] == obs["observer_hash"] == digest
                        and obs["certified"] == "True"
                    )
                    counters = {k: int(obs[k]) for k in COUNTERS}
                    source = "../counts/certified.csv"
                records.append(
                    dict(
                        target=family,
                        pdb=pdb,
                        arm=role,
                        seed=SEED,
                        top1_A=errors[0],
                        oracle_A=min(errors),
                        modes=len(errors),
                        pool_sha256=digest,
                        binary_sha256=actual[role],
                        counter_source=source,
                        **counters,
                        **result,
                    )
                )
    assert len(records) == 8
    with (out / "replay.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(records[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(records)
    with tarfile.open(out / "replay.tar.xz", "w:xz") as tar:
        for path in sorted(raw.iterdir()):
            tar.add(path, arcname=path.name)
    print(
        f"8/8 native serializations and {sum(r['modes'] for r in records)} modes matched across four rebuilt engines and two eligible cognates."
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("bins", "work", "out"):
        p.add_argument(name, type=lambda s: Path(s).resolve())
    run(**vars(p.parse_args()))
