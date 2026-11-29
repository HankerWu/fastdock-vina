"""Rerun the frozen historical external fixtures and verify every resulting pose."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import shutil
import sys
import tarfile
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
sys.path.insert(0, str(BENCH / "block_validation"))
import regression as old

FAMILIES = (*old.historical.FAMILIES, *old.ADDITIONAL, "KIF11", "PDE6D")
OUT = HERE / "disclosed"


def handle(job):
    family, work, binary, results = job
    old.HERE = results.parent
    history = old.historical
    history.HERE = results.parent
    if family in old.ADDITIONAL:
        return old.latest(family, work, binary)
    out = results / family
    if family in history.FAMILIES:
        if binary:
            return history.collect(family, work, binary)
        fixtures = history.fixture(family, work / "fixtures")
    else:
        external_panel = history.previous.load("registered_kif_pde", BENCH / "block_validation/holdout.py").external_panel
        external = history.external
        external.structures = external_panel.structures
        external.run_panel.replay.SEEDS = external_panel.SEEDS
        with tarfile.open(BENCH / "block_validation/inputs.tar.xz") as tar:
            tar.extractall(work / "fixtures", filter="data")
        fixtures = work / "fixtures" / family
        if binary:
            external.run(fixtures, work, "candidate", binary)
            external.evaluate.collect(work, out, ("candidate",))
            for filename in ("commands.json", "exclusions.json"):
                shutil.copyfile(work / "candidate" / filename, out / filename)
    receipt = history.external.verify(fixtures, out)
    if binary:
        (out / "verification.json").write_text(json.dumps(receipt, indent=2) + "\n")
    else:
        assert receipt == json.loads((out / "verification.json").read_text())


def summarize(out, results=OUT):
    from evaluate import summaries, read
    from run_panel import csvfile
    out.mkdir(parents=True, exist_ok=True)
    cells = [r for r in read(BENCH / "block_validation/comparison/cells.csv") if r["arm"] != "candidate"]
    nine = [r for r in read(HERE / "fixed/cells.csv") if r["cohort"] == "reciprocal"]
    for family in FAMILIES:
        group = read(results / family / "cells.csv")
        if family in old.historical.previous.DATA:
            nine.extend(r for r in group if r["cohort"] == "reciprocal")
        else:
            cells.extend(dict(r, cohort=family + "_" + r["cohort"]) for r in group)
    assert len(nine) == 36
    cells.extend(dict(r, cohort="nine_target_reciprocal") for r in nine)
    csvfile(out / "cells.csv", cells)
    summaries(out)
    summary = read(out / "summary.csv")
    computed = {(r["cohort"], r["arm"]): r for r in summary if r["target"] == "ALL"}
    planned = []
    reference = read(BENCH / "block_validation/comparison/pose_ledger.csv")
    for r in reference:
        label = r["cohort"]
        if not (label.startswith(FAMILIES) or label == "nine_target_reciprocal"): continue
        if r["target"] != "ALL": continue
        key = label, r["arm"]
        if key in computed:
            x = computed[key].copy()
        else:
            x = dict.fromkeys(summary[0], "")
            x.update(cohort=label, arm=r["arm"], target="ALL", scheduled=0, valid=0, empty=0, failed=0)
        assert int(x["scheduled"]) + int(r["unprepared"] or 0) == int(r["scheduled"])
        x["scheduled"], x["unprepared"] = r["scheduled"], r["unprepared"] or 0
        planned.append(x)
    csvfile(out / "planned.csv", planned)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    actions = p.add_subparsers(dest="op", required=True)
    run = actions.add_parser("run")
    for name in ("work", "binary"):
        run.add_argument(name, type=lambda x: Path(x).resolve())
    run.add_argument("--output-root", type=lambda x: Path(x).resolve(), default=HERE)
    actions.add_parser("check")
    actions.add_parser("summarize")
    args = p.parse_args()
    if args.op == "summarize":
        summarize(OUT / "comparison")
    elif args.op == "run":
        results = args.output_root / "disclosed"
        with ProcessPoolExecutor(3, max_tasks_per_child=1) as pool:
            list(pool.map(handle, [(f, args.work / f, args.binary, results) for f in FAMILIES]))
        summarize(results / "comparison", results)
    else:
        with TemporaryDirectory() as tmp:
            with ProcessPoolExecutor(3, max_tasks_per_child=1) as pool:
                list(pool.map(handle, [(f, Path(tmp) / f, None, OUT) for f in FAMILIES]))
            out = Path(tmp) / "comparison"
            summarize(out)
            for f in out.iterdir():
                assert f.read_bytes() == (OUT / "comparison" / f.name).read_bytes(), f.name
