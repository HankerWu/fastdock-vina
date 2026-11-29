"""Replay the candidate on all previously disclosed external families."""

import argparse
import json
from pathlib import Path
import shutil
import sys
import tarfile
import tempfile

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
sys.path.insert(0, str(BENCH / "transition_round"))
import disclosed_panel as historical

historical.HERE = HERE
last = historical.previous.load(
    "adrb2_xiap", BENCH / "transition_validation/holdout.py"
)
ADDITIONAL = ("ADRB2", "XIAP")


def latest(family, work, binary):
    out = HERE / "disclosed" / family
    with tarfile.open(
        BENCH / "transition_validation/external/inputs.tar.xz"
    ) as archive:
        archive.extractall(work / "inputs", filter="data")
    fixtures = work / "inputs" / family
    external = historical.external
    external.structures = last.structures
    external.run_panel.replay.SEEDS = last.registered.SEEDS
    if binary:
        external.run(fixtures, work, "candidate", binary)
        external.evaluate.collect(work, out, ("candidate",))
        for name in ("commands.json", "exclusions.json"):
            shutil.copyfile(work / "candidate" / name, out / name)
        receipt = external.verify(fixtures, out)
        (out / "verification.json").write_text(json.dumps(receipt, indent=2) + "\n")
    else:
        assert external.verify(fixtures, out) == json.loads(
            (out / "verification.json").read_text()
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("run", "check"))
    parser.add_argument("work", type=Path, nargs="?")
    parser.add_argument("binary", type=Path, nargs="?")
    args = parser.parse_args()
    if args.mode == "run":
        for family in historical.FAMILIES:
            historical.collect(
                family, args.work.resolve() / family, args.binary.resolve()
            )
        for family in ADDITIONAL:
            latest(family, args.work.resolve() / family, args.binary.resolve())
    else:
        historical.verify()
        with tempfile.TemporaryDirectory() as tmp:
            for family in ADDITIONAL:
                latest(family, Path(tmp) / family, None)
