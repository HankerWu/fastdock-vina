"""Compare the rebuilt-engine raw publications with the primary archive, source and stage-counter receipts."""

import json
import re
import tarfile
from pathlib import Path

from build import EXP, HERE, ROLES, sha
from rerun import COGNATES, COUNTERS, SEED, read


def check(directory):
    builds = {
        b["role"]: b for b in json.loads((directory / "identity.json").read_text())
    }
    certified = {
        (r["panel"], r["key"]): r for r in read(HERE.parent / "counts/certified.csv")
    }
    assert set(builds) == set(ROLES)
    for role, rec in builds.items():
        source = json.loads((directory / f"{role}.json").read_text())
        assert all(
            source[k] == rec[k]
            for k in ("binary_sha256", "revision", "src_tree", "version")
        )
        if role == "candidate":
            original = json.loads((EXP / "candidate-build.json").read_text())
            assert all(
                rec[k] == original[k] for k in ("binary_sha256", "revision", "src_tree")
            )
        else:
            assert (
                source["historical_hash_matches"] and source["help_and_version_match"]
            )
    cells = {(r["target"], r["arm"]): r for r in read(directory / "replay.csv")}
    assert len(cells) == 8
    with tarfile.open(directory / "replay.tar.xz") as raw:
        for family, pdb in COGNATES:
            base = HERE.parent / family
            binaries = json.loads((base / "binaries.json").read_text())
            prior = {r["key"]: r for r in read(base / "cells.csv")}
            with tarfile.open(base / "raw.tar.xz") as original:
                for role in ROLES:
                    key = f"cognate-{pdb}-{pdb}-{SEED}-{role}"
                    a, b = cells[family, role], prior[key]
                    assert (
                        a["binary_sha256"]
                        == binaries[role]
                        == builds[role]["binary_sha256"]
                    )
                    name = key + ".pdbqt"
                    data = raw.extractfile(name).read()
                    assert (
                        data == original.extractfile(name).read()
                        and sha(data) == a["pool_sha256"] == b["pool_sha256"]
                    )
                    assert (
                        a["modes"] == b["modes"]
                        and abs(float(a["top1_A"]) - float(b["first"])) < 1e-10
                    )
                    if role in ("official", "parent"):
                        cert = certified[family, key]
                        assert cert["certified"] == "True" and cert[
                            "stock_hash"
                        ] == cert["observer_hash"] == sha(data)
                        assert all(a[k] == cert[k] for k in COUNTERS)
                    else:
                        log = raw.extractfile(key + ".log").read().decode()
                        for k in COUNTERS:
                            fields = re.findall(r"\b" + k + r"=(\d+)", log)
                            assert fields and sum(map(int, fields)) == int(a[k]) == int(
                                b[k]
                            )
    print(
        "4 source/ELF identities and 8 native replay pools, 72 poses, all counter sources verified."
    )


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("results", nargs="?", type=Path, default=HERE)
    check(p.parse_args().results)
