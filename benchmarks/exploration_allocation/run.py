"""Run native defaults or expanded old external families on one real search executable."""

import argparse
import json
from pathlib import Path
import shutil
import sys
import tarfile

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
sys.path.insert(0, str(BENCH / "rebaseline_search"))
from fixed import execute_cell, panel
from completion import archive


def defaults(binary, work, out):
    raw = work / "raw"
    raw.mkdir(parents=True)
    cells = [s for s in panel.panel(work / "fixtures") if s[0] == "default"]
    results = [execute_cell(("preimage", binary, raw, c)) for c in cells]
    panel.csvfile(work / "cells.csv", [r for r, _ in results])
    panel.csvfile(work / "ranks.csv", [m for _, ranks in results for m in ranks])
    (work / "binary.sha256").write_text(panel.digest(binary) + "\n")
    archive(work, out, 5)


def external_family(family, binary, work, out):
    sys.path.insert(0, str(BENCH / "landscape_reconstruction"))
    sys.argv.append("--expanded")
    from holdout import external_panel
    import external

    fixtures = work / "fixtures"
    with tarfile.open(BENCH / "landscape_reconstruction/inputs.tar.xz") as tar:
        tar.extractall(fixtures, filter="data")
    fixtures /= family
    external.structures = external_panel.structures
    external.run_panel.replay.SEEDS = external_panel.SEEDS
    external.run(fixtures, work, "candidate", binary)
    external.evaluate.collect(work, out, ("candidate",))
    for name in ("commands.json", "exclusions.json"):
        shutil.copyfile(work / "candidate" / name, out / name)
    receipt = external.verify(fixtures, out)
    (out / "verification.json").write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("group", choices=["default", "KEAP1", "USP7"])
    for item in ("binary", "work", "out"):
        p.add_argument(item, type=lambda s: Path(s).resolve())
    args = p.parse_args()
    if args.group == "default":
        defaults(args.binary, args.work, args.out)
    else:
        external_family(args.group, args.binary, args.work, args.out)
