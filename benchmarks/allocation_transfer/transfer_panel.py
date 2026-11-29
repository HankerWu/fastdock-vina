"""Frozen families, with deposition residue indices translated to UniProt numbering."""

import sys
from pathlib import Path
import json

BENCH = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BENCH / "rebaseline_validation"))
import external_panel

external_panel.PAIRS = {
    "SIGMAR1": [("5HK1", "61W"), ("5HK2", "61V"), ("6DK1", "GM4")],
    "WDR5": [("4QL1", "35Q"), ("6E1Y", "HLM"), ("6E22", "HLS")],
}
external_panel.ACCESSIONS = {"SIGMAR1": "Q99720", "WDR5": "P61964"}
external_panel.SEEDS = (292001, 292007)

ARMS = ("official", "parent", "stable", "candidate", "de", "blind")


def prepare(target, fixtures, corrected):
    import subprocess

    original = subprocess.run

    def run(command, *args, **kwargs):
        if corrected and command[1:3] == ["-m", "meeko.cli.mk_prepare_receptor"]:
            command = [
                command[0],
                str(Path(__file__).with_name("meeko_topology.py")),
                *command[3:],
            ]
        return original(command, *args, **kwargs)

    subprocess.run = run
    try:
        sys.argv = [sys.argv[0], target, str(fixtures), "prepare"]
        external_panel.main()
    finally:
        subprocess.run = original


if __name__ == "__main__":
    from functools import partial
    import argparse

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("target", choices=external_panel.PAIRS)
    p.add_argument("fixtures", type=Path)
    sub = p.add_subparsers(dest="action", required=True)
    prep = sub.add_parser("prepare")
    prep.add_argument("--corrected", action="store_true")
    run = sub.add_parser("run")
    run.add_argument("work", type=Path)
    run.add_argument("arm", choices=ARMS)
    run.add_argument("binary", type=Path)
    args = p.parse_args()
    if args.action == "prepare":
        prepare(args.target, args.fixtures, args.corrected)
    else:
        import external

        assert (
            json.loads((args.fixtures / "manifest.json").read_text())[0]["target"]
            == args.target
        )
        external.structures = partial(external_panel.structures, uniprot_numbering=True)
        external.run_panel.replay.SEEDS = external_panel.SEEDS
        external.run_panel.PRO_COUNTERS += ("de", "blind")
        external.run(
            args.fixtures.resolve(),
            args.work.resolve(),
            args.arm,
            args.binary.resolve(),
        )
