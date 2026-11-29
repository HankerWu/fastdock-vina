"""Run the registered seven native engines and reconstruct all transferred references."""

import argparse
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
from unittest.mock import patch

import gemmi

from prepare import BENCH, external_panel

HERE = Path(__file__).resolve().parent
ARMS = ("official", "parent", "stable", "de", "blind", "detached", "candidate")
EXTRA = ("de", "blind", "detached")
SEEDS = external_panel.SEEDS
import external


def checked_cases(fixtures):
    cases, omitted = external_panel.structures(fixtures, uniprot_numbering=True)
    sequence = "".join((HERE / "numbering/Q96SW2.fasta").read_text().splitlines()[1:])
    for case in cases:
        pdb = case["pdb"]
        key = pdb.lower()
        sifts = json.loads((HERE / "numbering" / (key + ".json")).read_text())
        (segment,) = sifts[key]["UniProt"]["Q96SW2"]["mappings"]
        assert segment["identity"] == 1 and segment["chain_id"] == case["chain"]
        assert segment["unp_start"] - segment["start"]["residue_number"] == (
            47 if pdb == "4TZ4" else 0
        )
        # Both auth_seq_id series agree with the canonical UniProt sequence,
        # despite the historical 4TZ4 DBREF listing a different uniform offset.
        auth = {}
        for residue_key, xyz in case["ca"].items():
            resid, name = residue_key.split(":")
            n = int(resid) + case["offset"]
            if (
                not (1 <= n <= len(sequence))
                or gemmi.find_tabulated_residue(name).one_letter_code != sequence[n - 1]
            ):
                raise ValueError(f"{pdb} residue {n}/{name} inconsistent with UniProt")
            auth[f"{n}:{name}"] = xyz
        case["ca"] = auth
    return cases, omitted


def run(fixtures, work, arm, binary):
    external.structures = checked_cases
    external.run_panel.replay.SEEDS = SEEDS
    external.run_panel.PRO_COUNTERS += EXTRA
    external.run(fixtures.resolve(), work.resolve(), arm, binary.resolve())


def verify(fixtures, result):
    # Separate Python process for the CCD verifier, whose historical imports
    # would otherwise share a module name with four_versions/verify.py.
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)
        with tarfile.open(result / "raw.tar.xz") as arc:
            arc.extractall(tmp / "raw", filter="data")
        for name in ("cells.csv", "ranks.csv"):
            shutil.copyfile(result / name, tmp / name)
        geometry = json.loads(
            subprocess.check_output(
                [
                    sys.executable,
                    str(BENCH / "search_trial_nov28/verify_external.py"),
                    fixtures,
                    tmp,
                ],
                text=True,
            )
        )
        rows = external.evaluate.read(result / "cells.csv")
        commands = json.loads((result / "commands.json").read_text())
        assert set(commands) == {r["key"] for r in rows}
        assert {
            (r["arm"], int(r["seed"]), r["query"], r["receiver"]) for r in rows
        } == {
            (arm, seed, q, t)
            for arm in ARMS
            for seed in SEEDS
            for q in ("4TZ4", "8D7V")
            for t in ("4TZ4", "8D7V")
        }
        for row in rows:
            command = commands[row["key"]]["argv"]
            opts = [v for v in command[1:] if v != "--search_counters"]
            flags = dict(zip(opts[::2], opts[1::2], strict=True))
            assert flags["--seed"] == row["seed"] and flags["--cpu"] == "1"
            assert flags["--max_evals"] == "12000" and flags["--exhaustiveness"] == "3"
            assert flags["--num_modes"] == "9" and flags["--energy_range"] == "100"
            assert Path(flags["--receptor"]).parent.name == row["receiver"]
            assert Path(flags["--ligand"]).parent.name == row["query"]
            if row["arm"] in ("official", "parent"):
                continue
            log = (tmp / "raw" / (row["key"] + ".log")).read_text()
            for count in ("hunt_evals", "second_evals", "explicit_evals"):
                vals = re.findall(r"\b" + count + r"=(\d+)", log)
                assert vals and sum(map(int, vals)) == int(row[count])
        return geometry


def collect(fixtures, runs, out):
    from collections import defaultdict
    from external import evaluate

    evaluate.collect(runs, out, arms=ARMS)
    with patch.object(evaluate, "ARMS", ARMS):
        evaluate.summaries(out)
    commands = {}
    for arm in ARMS:
        commands.update(json.loads((runs / arm / "commands.json").read_text()))
    external.dump(out / "commands.json", commands)
    external.dump(out / "independent.json", verify(fixtures, out))
    by_key = defaultdict(list)
    for row in evaluate.read(out / "ranks.csv"):
        by_key[row["key"]].append(float(row["rmsd"]))
    external.run_panel.csvfile(
        out / "best3.csv",
        [dict(key=key, best3_A=min(vals[:3])) for key, vals in by_key.items()],
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="action", required=True)
    for action in ("run", "collect", "verify"):
        cmd = sub.add_parser(action)
        cmd.add_argument("fixtures", type=Path)
        if action != "verify":
            cmd.add_argument("work", type=Path)
        if action == "run":
            cmd.add_argument("arm", choices=ARMS)
            cmd.add_argument("binary", type=Path)
        else:
            cmd.add_argument("results", type=Path)
    a = p.parse_args()
    if a.action == "run":
        run(a.fixtures, a.work, a.arm, a.binary)
    elif a.action == "collect":
        collect(a.fixtures, a.work, a.results)
    else:
        print(json.dumps(verify(a.fixtures, a.results), indent=2))
