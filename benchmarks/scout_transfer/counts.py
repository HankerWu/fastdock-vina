"""Observe upstream E/G work, accepting only byte-identical native pose pools."""

import argparse
import json
from pathlib import Path
import re
import tarfile
import tempfile

from panel import BENCH, HERE, external

FIELDS = ("hunt_evals", "second_evals", "explicit_evals")
UPSTREAM = ("official", "parent")


def counts(log):
    matches = [re.findall(r"\b" + field + r"=(\d+)", log) for field in FIELDS]
    assert [len(v) for v in matches] == [3, 3, 1]
    return {field: sum(map(int, vs)) for field, vs in zip(FIELDS, matches)}


def verify(out):
    expected = json.loads(
        (BENCH / "transition_validation/counters/binaries.json").read_text()
    )
    native = {r["key"]: r for r in external.evaluate.read(out / "cells.csv")}
    obs = external.evaluate.read(out / "upstream_counts.csv")
    assert {r["key"] for r in obs} == {
        k for k, r in native.items() if r["arm"] in UPSTREAM
    }
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)
        with tarfile.open(out / "observer.tar.xz") as t:
            t.extractall(tmp, filter="data")
        for r in obs:
            k = r["key"]
            assert r["elf_sha256"] == expected[native[k]["arm"]]
            assert (
                external.run_panel.digest(tmp / (k + ".pdbqt"))
                == native[k]["pool_sha256"]
            )
            assert counts((tmp / (k + ".log")).read_text()) == {
                f: int(r[f]) for f in FIELDS
            }


def observe(fixtures, bins, out):
    expected = json.loads(
        (BENCH / "transition_validation/counters/binaries.json").read_text()
    )
    cmds = json.loads((out / "commands.json").read_text())
    rows = []
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)
        for r in external.evaluate.read(out / "cells.csv"):
            arm, key = r["arm"], r["key"]
            if arm not in UPSTREAM:
                continue
            cmd = list(cmds[key]["argv"])
            cmd[0] = str((bins / arm / "vina").resolve())
            digest = external.run_panel.digest(Path(cmd[0]))
            assert digest == expected[arm]
            for flag, path in {
                "--out": tmp / (key + ".pdbqt"),
                "--ligand": fixtures / r["query"] / "ligand.pdbqt",
                "--receptor": fixtures / r["receiver"] / "receptor.pdbqt",
            }.items():
                cmd[cmd.index(flag) + 1] = str(path.resolve())
            cost = external.run_panel.execute(cmd, tmp / (key + ".log"), 180)
            assert cost["status"] == "ok"
            assert external.run_panel.digest(tmp / (key + ".pdbqt")) == r["pool_sha256"]
            (tmp / (key + ".argv.json")).write_text(json.dumps(cmd) + "\n")
            rows.append(
                dict(
                    key=key,
                    arm=arm,
                    elf_sha256=digest,
                    **counts((tmp / (key + ".log")).read_text()),
                    **cost,
                )
            )
        external.run_panel.csvfile(out / "upstream_counts.csv", rows)
        with tarfile.open(out / "observer.tar.xz", "w:xz") as t:
            for f in sorted(tmp.iterdir()):
                t.add(f, arcname=f.name)
    verify(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--observe", nargs=2, type=Path, metavar=("FIXTURES", "PASSIVE_BINS")
    )
    a = parser.parse_args()
    out = HERE / "topology"
    if a.observe:
        observe(*a.observe, out)
    else:
        verify(out)
