"""Recompute published geometry, four-source panels and the crossed mutation-origin effects."""

import argparse
from collections import defaultdict
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path
import statistics
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
refspec = spec_from_file_location(
    "transition_comparison", BENCH / "transition_validation/analyze.py"
)
old = module_from_spec(refspec)
refspec.loader.exec_module(old)
from evaluate import verify, read
from run_panel import csvfile

FIELDS = (
    "first",
    "best5",
    "best",
    "regret",
    "hunt_evals",
    "second_evals",
    "explicit_evals",
)
KEY = ("target", "query", "receiver", "seed")


def frame():
    prior = [
        dict(r, arm="transfer" if r["arm"] == "candidate" else r["arm"])
        for r in old.grouped_rows()
        if r["panel"] in ("fixed", "eight_streams")
    ]
    for panel, part in (("fixed", "fixed"), ("eight_streams", "eight")):
        for r in read(HERE / part / "cells.csv"):
            prior.append(dict(r, panel=panel))
            if r["cohort"] == "default":
                prior.append(dict(r, panel=panel, cohort="default_completed"))
    return prior


def calculate(out):
    out.mkdir(parents=True, exist_ok=True)
    frames = frame()
    # Use exactly the same quantile definition, failure handling and paired summaries as last round.
    original = old.grouped_rows
    old.grouped_rows = lambda: frames
    try:
        old.analyze(out)
    finally:
        old.grouped_rows = original
    reports = {}
    for part, n in [
        ("fixed", 65),
        ("eight", 80),
        ("converse", 100),
        ("quenched_eight", 80),
    ]:
        reports[part] = verify(HERE / part, n)
        assert reports[part] == json.loads(
            (HERE / part / "verification.json").read_text()
        )
        name = {"fixed": "candidate", "eight": "candidate", "converse": "converse"}.get(
            part
        )
        if name:
            assert (HERE / part / "binary.sha256").read_text().strip() == json.loads(
                (HERE / f"{name}-build.json").read_text()
            )["binary_sha256"]
    pre = BENCH / "rebaseline_search"
    assert (HERE / "quenched_eight/binary.sha256").read_text() == (
        pre / "preimage/binary.sha256"
    ).read_text()

    def data(parts):
        result = {}
        for part in parts:
            for r in read(part / "cells.csv"):
                if r["cohort"] != "reciprocal":
                    continue
                k = tuple(r[n] for n in KEY)
                assert k not in result
                result[k] = r
        return result

    labels = ("preimage", "internal", "rigid", "quenched")
    arms = dict(
        zip(
            labels,
            [
                data([pre / "preimage", pre / "seeds/candidate"]),
                data([HERE / "fixed", HERE / "eight"]),
                data([HERE / "converse"]),
                data([pre / "quenched", HERE / "quenched_eight"]),
            ],
            strict=True,
        )
    )
    keys = set(arms["internal"])
    assert len(keys) == 100 and all(set(v) == keys for v in arms.values())
    paired = []
    summary = defaultdict(list)
    for k in sorted(keys):
        panel = "old_two" if k[-1] in ("85231", "85237") else "eight_streams"
        entries = {name: rows[k] for name, rows in arms.items()}
        assert all(r["status"] == "ok" for r in entries.values())
        for f in FIELDS:
            vals = {name: float(r[f]) for name, r in entries.items()}
            terms = {
                "internal_at_input_rigid": vals["internal"] - vals["preimage"],
                "internal_at_returned_rigid": vals["quenched"] - vals["rigid"],
                "rigid_at_input_internal": vals["rigid"] - vals["preimage"],
                "rigid_at_returned_internal": vals["quenched"] - vals["internal"],
                "interaction": vals["quenched"]
                - vals["rigid"]
                - vals["internal"]
                + vals["preimage"],
            }
            obs = dict(**vals, **terms)
            paired.append(dict(panel=panel, **dict(zip(KEY, k)), metric=f, **obs))
            for t in ("ALL", k[0]):
                summary[panel, t, f].append(obs)
    output = []
    for (p, t, f), group in sorted(summary.items()):
        output.append(
            dict(
                panel=p,
                target=t,
                metric=f,
                n=len(group),
                **{k: statistics.mean(row[k] for row in group) for k in group[0]},
            )
        )
    csvfile(out / "factor_pairs.csv", paired)
    csvfile(out / "factor.csv", output)
    (out / "audit.json").write_text(json.dumps(reports, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    if p.parse_args().write:
        calculate(HERE / "comparison")
    else:
        with TemporaryDirectory() as d:
            dest = Path(d)
            calculate(dest)
            for f in dest.iterdir():
                assert f.read_bytes() == (HERE / "comparison" / f.name).read_bytes(), (
                    f.name
                )
        print(
            "Verified all four coordinate archives, repeated seeds and factorial contrasts"
        )
