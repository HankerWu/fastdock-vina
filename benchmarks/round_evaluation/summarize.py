"""Recalculate paired per-cell regressions, tail distributions and native objective costs."""

import argparse
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
sys.path.insert(0, str(BENCH / "search_reconstruction_round"))
import analyze as history
from evaluate import read, verify
from run_panel import csvfile


def cells():
    data = [
        dict(r, arm="differential" if r["arm"] == "candidate" else r["arm"])
        for r in history.observations()
        if r["panel"] == "fixed"
    ]
    for r in read(HERE / "fixed/cells.csv"):
        data.append(dict(r, panel="fixed"))
        if r["cohort"] == "default":
            data.append(dict(r, cohort="default_completed", panel="fixed"))
    old = BENCH / "search_reconstruction_round/disclosed/comparison"
    new = HERE / "disclosed/comparison"
    data += [dict(r, panel="regression") for r in read(new / "cells.csv")]
    data += [
        dict(r, panel="regression", arm="differential")
        for r in read(old / "cells.csv")
        if r["arm"] == "candidate"
    ]
    return data


def calculate(out):
    data = cells()
    history.validation.grouped_rows = lambda: data
    history.validation.analyze(out)
    # Only complete, recorded E/G triples are summed; missing passive upstream counts do not become zero.
    groups = {}
    for r in data:
        groups.setdefault((r["panel"], r["cohort"], r["arm"]), []).append(r)
    budgets = []
    fields = ("hunt_evals", "second_evals", "explicit_evals")
    for (panel, cohort, arm), rows in sorted(groups.items()):
        present = [r for r in rows if all(r[k] not in ("", None) for k in fields)]
        budgets.append(
            dict(
                panel=panel,
                cohort=cohort,
                arm=arm,
                scheduled=len(rows),
                native_counted=len(present),
                **{
                    k: sum(int(r[k]) for r in present) if present else None
                    for k in fields
                },
            )
        )
    csvfile(out / "native_counts.csv", budgets)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    assert verify(HERE / "fixed", 65)
    if p.parse_args().write:
        calculate(HERE / "comparison")
    else:
        with TemporaryDirectory() as d:
            calculate(Path(d))
            for f in Path(d).iterdir():
                assert f.read_bytes() == (HERE / "comparison" / f.name).read_bytes(), (
                    f.name
                )
