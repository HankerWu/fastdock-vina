"""Capture a consistent set of sealed native jobs while workers run. Archive only new receipts."""

import argparse
import json
import shutil
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
sys.path.insert(0, str(BENCH))
from archive_runs import pack, restore
from run import sha
from verify_panel import verify

PLAN_HASHES = (
    "425a72fcef96889a3864ae91ef9587197596c9f66dc63c4f3cefea918b4c5d9e",
    "93686409778e9978b7119d796ca35fcf14f7ca2efc5c75e2b2426c21177bee76",
)


def link_receipt(receipt, root):
    key = receipt.parent.name
    path = root / "jobs" / key[:2] / key
    path.parent.mkdir(parents=True, exist_ok=True)
    path.symlink_to(receipt.parent, target_is_directory=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("live", "data", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Choose a fresh output directory to preserve previous archives")
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        work = Path(tmp)
        base, delta, snapshot = [work / name for name in ("base", "delta", "all")]
        restore(base, BENCH / "structural/raw/native")
        snapshot.mkdir()
        delta.mkdir()
        for h in PLAN_HASHES:
            path = args.live / f"plan-{h[:16]}.json"
            if sha(path) != h:
                raise ValueError(f"Schedule mismatch: {path}")
            for dest in (delta, snapshot):
                shutil.copyfile(path, dest / path.name)
        old = {p.parent.name: p for p in base.glob("jobs/*/*/receipt.json")}
        seen = set()
        for path in sorted(args.live.resolve().glob("jobs/*/*/receipt.json")):
            key = path.parent.name
            # run_one writes its receipt in a temporary sibling before the atomic rename.
            if len(key) != 64 or any(c not in "0123456789abcdef" for c in key):
                continue
            seen.add(key)
            link_receipt(path, snapshot)
            if key in old:
                if sha(old[key]) != sha(path):
                    raise ValueError(f"Historical receipt changed: {key}")
            else:
                link_receipt(path, delta)
        if len(old) != 132 or not old.keys() <= seen:
            raise ValueError("Restore structural/raw/native before checkpointing")
        report = verify(
            snapshot,
            args.data,
            None,
            BENCH / "panel/lock.json",
            BENCH / "panel/tasks.csv",
        )
        if report["planned"] != 3542:
            raise ValueError("Incomplete native extension plans")
        output = work / "sealed"
        pack(delta, output, shard_size=180000)
        output.rename(args.output)
        print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
