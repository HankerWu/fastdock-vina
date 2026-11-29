"""Restore all 100-target ready-to-run inputs, including the six apo receivers."""

import argparse
import json
from pathlib import Path
import tarfile

from run import sha
from unpack_inputs import restore

HERE = Path(__file__).resolve().parent


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    restore(HERE / "input_cache", HERE / "release/inventory.json", a.output)
    expected = json.loads((HERE / "panel/lock.json").read_text())["inputs"]
    with tarfile.open(HERE / "panel/apo_inputs.tar.xz", "r:xz") as archive:
        for member in archive:
            if (
                not member.isfile()
                or not member.name.startswith("apo/")
                or member.name not in expected
            ):
                raise ValueError("Unexpected apo fixture")
            archive.extract(member, a.output, filter="data")
    if any(sha(a.output / k) != v for k, v in expected.items()):
        raise ValueError("Structural input archive mismatch")
    print(f"Verified all {len(expected)} structural input files")


if __name__ == "__main__":
    main()
