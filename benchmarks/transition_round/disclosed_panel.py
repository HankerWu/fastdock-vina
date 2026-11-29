"""Run the new candidate on the seven disclosed additional families and replay each pose."""

import argparse
import json
import shutil
import sys
import tarfile
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
sys.path.insert(0, str(BENCH / "rebaseline_search"))
import disclosed as previous

external = previous.external
later = previous.load(
    "registered_pairs", BENCH / "rebaseline_validation/external_panel.py"
)
FAMILIES = (*previous.DATA, *later.PAIRS)


def fixture(family, work):
    if family in previous.DATA:
        archive, external.structures = previous.DATA[family]
        external.run_panel.replay.SEEDS = (85231, 85237)
    else:
        archive = "rebaseline_validation/external/inputs.tar.xz"
        external.structures = later.structures
        external.run_panel.replay.SEEDS = later.SEEDS
    with tarfile.open(BENCH / archive) as arc:
        arc.extractall(work, filter="data")
    return work if family in previous.DATA else work / family


def collect(family, work, binary):
    out = HERE / "disclosed" / family
    fixtures = fixture(family, work / "fixtures")
    external.run(fixtures, work, "candidate", binary)
    external.evaluate.collect(work, out, ("candidate",))
    for name in ("commands.json", "exclusions.json"):
        shutil.copyfile(work / "candidate" / name, out / name)
    receipt = external.verify(fixtures, out)
    (out / "verification.json").write_text(json.dumps(receipt, indent=2) + "\n")


def verify():
    for family in FAMILIES:
        out = HERE / "disclosed" / family
        with tempfile.TemporaryDirectory() as tmp:
            fixtures = fixture(family, Path(tmp))
            assert external.verify(fixtures, out) == json.loads(
                (out / "verification.json").read_text()
            )


def summarize(fixed_cells, out):
    out.mkdir(parents=True, exist_ok=True)
    read = external.evaluate.read
    hist = BENCH / "rebaseline_search/disclosed/pooled/cells.csv"

    def controls(path):
        return [
            (
                dict(
                    r,
                    arm="preimage",
                    key=r["key"].removesuffix("-candidate") + "-preimage",
                )
                if r["arm"] == "candidate"
                else r
            )
            for r in read(path)
        ]

    nine = controls(hist)
    nine += [
        r
        for r in read(fixed_cells)
        if r["cohort"] == "reciprocal" and r["arm"] == "candidate"
    ]
    for family in previous.DATA:
        nine += [
            r
            for r in read(HERE / "disclosed" / family / "cells.csv")
            if r["cohort"] == "reciprocal"
        ]
    assert len(nine) == len({r["key"] for r in nine}) == 5 * 36
    rows = [dict(r, cohort="nine_target_reciprocal") for r in nine]
    for family in later.PAIRS:
        baseline = BENCH / "rebaseline_validation/external" / family / "cells.csv"
        group = controls(baseline) + read(HERE / "disclosed" / family / "cells.csv")
        assert len(group) == len({r["key"] for r in group})
        rows.extend(dict(r, cohort=family + "_" + r["cohort"]) for r in group)
    external.run_panel.csvfile(out / "cells.csv", rows)
    external.evaluate.ARMS = ("official", "parent", "stable", "preimage", "candidate")
    external.evaluate.summaries(out)
    # Carry all original external exclusions through the reporting denominator.
    summaries = read(out / "summary.csv")
    for f in later.PAIRS:
        for arm in external.evaluate.ARMS:
            for cohort in ("cognate", "reciprocal"):
                name = f + "_" + cohort
                found = [
                    r
                    for r in summaries
                    if (r["arm"], r["cohort"], r["target"]) == (arm, name, "ALL")
                ]
                if found:
                    (row,) = found
                else:
                    row = dict.fromkeys(summaries[0], "")
                    row.update(
                        arm=arm,
                        cohort=name,
                        target="ALL",
                        scheduled="0",
                        valid="0",
                        empty="0",
                        failed="0",
                    )
                    summaries.append(row)
                row["unprepared"] = 16 - int(row["scheduled"])
                row["scheduled"] = 16
    external.run_panel.csvfile(
        out / "planned.csv",
        [dict(r, unprepared=r.get("unprepared", 0)) for r in summaries],
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    cmds = p.add_subparsers(dest="command", required=True)
    run = cmds.add_parser("run")
    run.add_argument("work", type=Path)
    run.add_argument("binary", type=Path)
    cmds.add_parser("check")
    summary = cmds.add_parser("summarize")
    summary.add_argument("fixed_cells", type=Path)
    summary.add_argument("out", type=Path)
    args = p.parse_args()
    if args.command == "check":
        verify()
    elif args.command == "summarize":
        summarize(args.fixed_cells, args.out)
    else:
        for f in FAMILIES:
            collect(f, args.work.resolve() / f, args.binary.resolve())
