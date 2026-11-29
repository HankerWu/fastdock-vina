"""Produce the four-source longitudinal and planned-denominator transfer tables."""

import argparse
import json
import tempfile
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
sys.path.insert(0, str(BENCH / "geometry_comparison/upstream/four_versions"))
from evaluate import read
from run_panel import csvfile

sys.path.insert(0, str(BENCH / "transition_round"))
import scaffolds

ROLES = ("official", "parent", "stable", "candidate")
SEARCH = BENCH / "search_reconstruction_round"
CONTROLS = BENCH / "reconstruction_controls_round"


def render(out):
    versions = json.loads(
        (BENCH / "block_validation/comparison/builds.json").read_text()
    )["versions"]
    new = json.loads((SEARCH / "candidate-build.json").read_text())
    versions["candidate"] = dict(
        revision="45b31ce700ff4700774eb2b065dda780a228b59b",
        original_commit=new["revision"],
        src_tree=new["src_tree"],
        binary_sha256=new["binary_sha256"],
        receipt="benchmarks/search_reconstruction_round/candidate-build.json",
    )
    expected = {k: versions[k]["binary_sha256"] for k in ROLES}
    assert all(
        json.loads((HERE / f / "binaries.json").read_text()) == expected
        for f in ("KEAP1", "USP7")
    )
    assert new["binary_sha256"] == (SEARCH / "fixed/binary.sha256").read_text().strip()
    (out / "builds.json").write_text(
        json.dumps(dict(versions=versions), indent=2) + "\n"
    )
    historical = [
        BENCH / "transition_validation/external/inputs.tar.xz",
        BENCH / "block_validation/inputs.tar.xz",
    ]
    chemistry = scaffolds.render(
        HERE / "inputs.tar.xz",
        historical,
        expected_ids=("4IQK", "4XMB", "5NGE", "6F5H"),
    )
    csvfile(
        out / "scaffolds.csv",
        [dict(r, receptor_eligible=int(r["pdb"] != "5NGE")) for r in chemistry],
    )
    fixed = []
    for r in read(SEARCH / "comparison/summary.csv"):
        if r["arm"] in ROLES and r["target"] == "ALL":
            fixed.append(
                dict(
                    r,
                    cohort=r["panel"] + "_" + r["cohort"],
                    wall_s_sum=r["sum_job_wall_s"],
                )
            )
    csvfile(out / "fixed.csv", fixed)
    external = []
    for fam in ("KEAP1", "USP7"):
        cells = read(HERE / fam / "cells.csv")
        for initial in (True, False):
            for cohort in ("cognate", "reciprocal"):
                for arm in ROLES:
                    scope = [
                        r
                        for r in cells
                        if r["arm"] == arm
                        and r["cohort"] == cohort
                        and (
                            ({r["query"], r["receiver"]}.isdisjoint({"4XMB", "5VS6"}))
                            == initial
                        )
                    ]
                    ok = [r for r in scope if r["status"] == "ok"]
                    vals = np.array([float(r["first"]) for r in ok])
                    qu = (
                        np.quantile(vals, [0.25, 0.5, 0.75, 0.9, 0.95])
                        if len(vals)
                        else [""] * 5
                    )
                    # Per target the extension adds one cognate, and four directed cross pairs.
                    plan = 8 if initial else 4 if cohort == "cognate" else 16
                    summary = dict(
                        target="ALL",
                        cohort=f"{fam}_{'original' if initial else 'added'}_{cohort}",
                        arm=arm,
                        scheduled=plan,
                        valid=len(ok),
                        unprepared=plan - len(scope),
                        empty=sum(r["status"] == "empty" for r in scope),
                        failed=sum(r["status"] not in ("ok", "empty") for r in scope),
                        gt5=sum(vals > 5),
                        gt10=sum(vals > 10),
                        **dict(zip(("q1", "median", "q3", "p90", "p95"), qu)),
                        peak_rss_kib=max(
                            (int(r["peak_rss_kib"]) for r in scope), default=""
                        ),
                        cpu_s=sum(float(r["cpu_s"]) for r in scope),
                        wall_s_sum=sum(float(r["wall_s"]) for r in scope),
                    )
                    for k in ("first", "best5", "best", "regret"):
                        summary["mean_" + k] = (
                            float(np.mean([float(r[k]) for r in ok])) if ok else ""
                        )
                    external.append(summary)
    csvfile(out / "external.csv", external)
    costs = []
    for path in (CONTROLS / "cost", CONTROLS / "confirmation"):
        name = (
            "matched.json" if (path / "matched.json").exists() else "confirmation.json"
        )
        if not (path / name).is_file():
            continue
        accepted = json.loads((path / name).read_text())
        for direction, seeds in accepted.items():
            for seed, v in seeds.items():
                if not v["accepted"]:
                    continue
                for arm in ROLES:
                    rs = [
                        r
                        for r in read(path / "cells.csv")
                        if r["arm"] == arm
                        and r["seed"] == str(seed)
                        and r["query"] + "-" + r["receiver"] == direction
                    ]
                    assert len(rs) == 3 and len({r["pool_sha256"] for r in rs}) == 1
                    r = rs[0]
                    costs.append(
                        dict(
                            target="ALL",
                            cohort="confirmed_cpu_" + direction + "_" + str(seed),
                            arm=arm,
                            scheduled=1,
                            valid=1,
                            mean_first=r["first"],
                            median=r["first"],
                            p95=r["first"],
                            mean_best5=r["best5"],
                            mean_best=r["best"],
                            mean_regret=r["regret"],
                            cpu_s=sum(float(x["cpu_s"]) for x in rs),
                            wall_s_sum=sum(float(x["wall_s"]) for x in rs),
                        )
                    )
    assert len(costs) == 4
    csvfile(out / "matched.csv", costs)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--write", action="store_true")
    out = HERE / "comparison"
    if p.parse_args().write:
        out.mkdir(exist_ok=True)
        render(out)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            render(Path(tmp))
            for f in Path(tmp).iterdir():
                assert f.read_bytes() == (out / f.name).read_bytes(), f.name
