"""Reconstruct all native search endpoints and the matched scout intervention from frozen archives."""

import argparse
from collections import defaultdict
import json
from pathlib import Path
import subprocess
import sys
import tarfile
from tempfile import TemporaryDirectory
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
RENEW = BENCH / "exploration_allocation"
sys.path.insert(0, str(BENCH / "search_reconstruction_round"))
# Load with an explicit module name because this script is also called analyze.py.
from importlib.util import module_from_spec, spec_from_file_location

spec = spec_from_file_location(
    "de_reference", BENCH / "search_reconstruction_round/analyze.py"
)
history = module_from_spec(spec)
spec.loader.exec_module(history)
import regression_history
from evaluate import read, verify
from run_panel import csvfile


def merged(out):
    rows = [
        dict(r, arm="de" if r["arm"] == "candidate" else r["arm"])
        for r in history.observations()
    ]

    def add(folder, panel, arm, defaults=False, select=None):
        for r in read(folder / "cells.csv"):
            if select is not None and not select(r):
                continue
            a = arm(r["arm"]) if callable(arm) else arm
            rows.append(dict(r, panel=panel, arm=a))
            if defaults and r["cohort"] == "default":
                rows.append(dict(r, panel=panel, arm=a, cohort="default_completed"))

    add(BENCH / "round_evaluation/fixed", "fixed", "renewal", True)
    add(RENEW / "blind/default", "fixed", "blind", True)
    for run in ("allocation", "blind"):
        add(
            RENEW / run / "eight",
            "eight_streams",
            "renewal" if run == "allocation" else "blind",
        )
    for fam in ("KEAP1", "USP7"):
        add(
            BENCH / "landscape_reconstruction" / fam,
            fam,
            lambda a: "de" if a == "candidate" else a,
        )
        for run in ("allocation", "blind"):
            add(RENEW / run / fam, fam, "renewal" if run == "allocation" else "blind")
    for arm, source in (("scout", "candidate"), ("detached", "detached")):
        add(HERE / arm / "fixed", "fixed", source, True)
        add(HERE / arm / "eight", "eight_streams", source)
        for fam in ("KEAP1", "USP7"):
            add(HERE / arm / fam, fam, source)

    # Explicitly point the historical nine-target aggregator to the new scout's 20 fixed reciprocal cells.
    regression = out / "disclosed"
    with patch.object(regression_history, "HERE", HERE / "scout"):
        regression_history.summarize(regression, HERE / "scout/disclosed")
    add(regression, "regression", lambda a: a)
    add(
        BENCH / "round_evaluation/disclosed/comparison",
        "regression",
        "renewal",
        select=lambda r: r["arm"] == "candidate",
    )
    add(
        BENCH / "search_reconstruction_round/disclosed/comparison",
        "regression",
        "de",
        select=lambda r: r["arm"] == "candidate",
    )
    for panel in ("SIGMAR1", "SIGMAR1_topology", "WDR5"):
        add(
            BENCH / "allocation_transfer" / panel,
            panel,
            lambda a: "renewal" if a == "candidate" else a,
        )
        add(HERE / "scout/disclosed" / panel, panel, "candidate")

    with patch.object(history.validation, "grouped_rows", return_value=rows):
        history.validation.analyze(out)
    grouped = defaultdict(list)
    for r in rows:
        grouped[r["panel"], r["cohort"], r["arm"]].append(r)
    work = []
    for (panel, cohort, arm), entries in sorted(grouped.items()):
        fields = ("hunt_evals", "second_evals", "explicit_evals")
        observed = [r for r in entries if all(r[f] not in ("", None) for f in fields)]
        work.append(
            dict(
                panel=panel,
                cohort=cohort,
                arm=arm,
                scheduled=len(entries),
                counted=len(observed),
                **{
                    k: sum(int(r[k]) for r in observed) if observed else None
                    for k in fields
                },
            )
        )
    csvfile(out / "native_work.csv", work)

    denominator = []
    for p in ("SIGMAR1", "SIGMAR1_topology", "WDR5", "KEAP1", "USP7"):
        seeds = 4 if p in ("KEAP1", "USP7") else 2
        for cohort, factors in (("cognate", 3), ("reciprocal", 6)):
            group = grouped[p, cohort, "candidate"]
            planned = seeds * factors
            denominator.append(
                dict(
                    panel=p,
                    cohort=cohort,
                    planned=planned,
                    attempted=len(group),
                    unprepared=planned - len(group),
                    ok=sum(r["status"] == "ok" for r in group),
                )
            )
    csvfile(out / "original_denominators.csv", denominator)


def audit(out, deep):
    out.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as tmp:
        with tarfile.open(BENCH / "landscape_reconstruction/inputs.tar.xz") as tar:
            tar.extractall(tmp, filter="data")
        for arm in ("scout", "detached"):
            digest = json.loads((HERE / (arm + "-build.json")).read_text())[
                "binary_sha256"
            ]
            for part, count in (("fixed", 65), ("eight", 80)):
                folder = HERE / arm / part
                assert verify(folder, count) == json.loads(
                    (folder / "verification.json").read_text()
                )
                assert (folder / "binary.sha256").read_text().strip() == digest
            for fam in ("KEAP1", "USP7"):
                result = HERE / arm / fam
                assert (
                    json.loads((result / "binaries.json").read_text())["candidate"]
                    == digest
                )
                # Reconstruct raw deposited reference, symmetry maps, and all output ranks.
                from external import verify as verify_family

                assert verify_family(Path(tmp) / fam, result) == json.loads(
                    (result / "verification.json").read_text()
                )
        if deep:
            subprocess.run(
                [sys.executable, HERE / "disclosed.py", Path(tmp) / "disclosed"],
                check=True,
            )
    merged(out)
    subprocess.run([sys.executable, HERE / "trace.py", out], check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument(
        "--deep",
        action="store_true",
        help="also verify all 14 additional disclosed preparations and ranks",
    )
    args = parser.parse_args()
    target = HERE / "comparison"
    if args.write:
        audit(target, args.deep)
    else:
        with TemporaryDirectory() as d:
            out = Path(d)
            audit(out, args.deep)
            for f in out.rglob("*"):
                if f.is_file():
                    assert (
                        f.read_bytes() == (target / f.relative_to(out)).read_bytes()
                    ), f
        print(
            "Verified native panels, common-population forks, discovery, retention and publication."
        )
