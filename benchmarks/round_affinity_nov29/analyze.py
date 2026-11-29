"""Archive native outputs or reconstruct rankings from PDBQT and assay source files."""

import argparse
import csv
from collections import defaultdict
from decimal import Decimal
import json
from pathlib import Path
import shutil
import statistics as st
import sys
import tarfile
import tempfile

import extra
import run
import evaluate
import verify
from scipy.stats import kendalltau, spearmanr

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "transition_round/affinity"
ARMS = tuple(run.ENGINES)


def put(path, obj):
    path.write_text(json.dumps(obj, indent=2) + "\n")


def extract(path, dest):
    with tarfile.open(path) as t:
        t.extractall(dest, filter="data")


def pack(work, ext, converse, returned):
    for name, base, subset in (
        ("frozen", work, ["outputs", "inputs.json"]),
        ("extension", ext, ["outputs", "preparation.json", "panel.csv"]),
        ("converse", converse, ["outputs"]),
        ("returned", returned, ["outputs", "wrapper_identity.json"]),
    ):
        if name == "extension":
            subset += [
                "prepared/" + r["compound"] + ".pdbqt" for r in extra.rows(ext / "panel.csv")
            ]
        out = HERE / name
        out.mkdir(exist_ok=True)
        with tarfile.open(out / "raw.tar.xz", "w:xz") as t:
            for path in subset:
                t.add(base / path, arcname=path)


def seed_directions(path, out):
    runs = extra.rows(path / "runs.csv")
    top = {
        (r["stage"], r["engine"], r["receptor"], r["compound"], r["seed"]): Decimal(r["top_score"])
        for r in runs
        if r["valid"] == "True"
    }
    eligible = [p for p in extra.rows(path / "pairs.csv") if Decimal(p["fold"]) >= 3]
    pairs = []
    for p in eligible:
        prefix = p["stage"], p["engine"], p["receptor"]
        rec = dict(p)
        gaps = []
        for seed in run.SEEDS:
            gap = None
            a = top.get((*prefix, p["stronger"], str(seed)))
            b = top.get((*prefix, p["weaker"], str(seed)))
            if a is not None and b is not None:
                gap = b - a
                gaps.append(gap)
            rec["gap_" + str(seed)] = gap
        rec["across_seeds"] = (
            ("correct" if min(gaps) > 0 else "wrong" if max(gaps) < 0 else "mixed_or_tied")
            if len(gaps) == len(run.SEEDS)
            else "incomplete"
        )
        pairs.append(rec)
    evaluate.write(out / "seed_margins.csv", pairs)
    stages = defaultdict(list)
    for p in pairs:
        stages[p["stage"], p["engine"]].append(p)
    result = []
    for (stage, arm), ps in stages.items():
        cnt = lambda state: sum(p["across_seeds"] == state for p in ps)
        result.append(
            dict(
                stage=stage,
                arm=arm,
                planned=len(ps),
                median_credit=sum(float(p["credit"] or 0) for p in ps),
                both_seeds_correct=cnt("correct"),
                both_seeds_wrong=cnt("wrong"),
                mixed_or_tied=cnt("mixed_or_tied"),
                incomplete=cnt("incomplete"),
            )
        )
    evaluate.write(out / "robustness.csv", result)
    grouped = defaultdict(list)
    for p in pairs:
        if p["stage"] == "nominal" and p["target"] == "BACE1":
            grouped[p["engine"], p["assay"], p["stronger"], p["weaker"]].append(p)
    receptor_pairs = []
    for (arm, assay, a, b), members in grouped.items():
        d = {p["receptor"]: p for p in members}
        assert set(d) == set(extra.RECEPTORS)
        r = dict(arm=arm, assay=assay, stronger=a, weaker=b)
        for state in extra.RECEPTORS:
            p = d[state]
            r["margin_" + state] = p["weaker_minus_stronger"]
            r["credit_" + state] = p["credit"]
            r["seed_agreement_" + state] = p["across_seeds"]
        receptor_pairs.append(r)
    evaluate.write(out / "bace_receptor_pairs.csv", receptor_pairs)
    return pairs


def grouped_metrics(out, pairs):
    ligands = extra.rows(out / "ligands.csv")
    scaffolds = defaultdict(list)
    for r in ligands:
        key = tuple(r[k] for k in ("stage", "engine", "target", "assay", "receptor", "scaffold"))
        scaffolds[key].append(r)
    series = []
    for (stage, arm, target, assay, state, scaffold), rows in scaffolds.items():
        kept = [r for r in rows if r["score"]]
        x = [float(r["value_nM"]) for r in kept]
        y = [float(r["score"]) for r in kept]
        defined = len(set(x)) > 1 and len(set(y)) > 1
        ids = {r["compound"] for r in rows}
        ps = [
            p
            for p in pairs
            if (p["stage"], p["engine"], p["assay"], p["receptor"]) == (stage, arm, assay, state)
            and {p["stronger"], p["weaker"]} <= ids
        ]
        series.append(
            dict(
                stage=stage,
                engine=arm,
                target=target,
                assay=assay,
                receptor=state,
                scaffold=scaffold,
                planned=len(rows),
                observed=len(kept),
                rho=spearmanr(x, y).statistic if defined else None,
                tau_b=kendalltau(x, y).statistic if defined else None,
                pairs_3x=len(ps),
                credit=sum(float(p["credit"] or 0) for p in ps),
            )
        )
    evaluate.write(out / "scaffolds.csv", series)
    strata = defaultdict(list)
    for r in extra.rows(out / "assays.csv"):
        if r["stage"] == "nominal" and int(r["expected_3x"]):
            strata[r["engine"], r["target"]].append(float(r["correct_3x"]) / int(r["expected_3x"]))
    targets = sorted({target for arm, target in strata})
    blocks = []
    for arm in sorted({arm for arm, target in strata}):
        score = {t: st.mean(strata[arm, t]) for t in targets}
        delta = [st.mean(strata["candidate", t]) - s for t, s in score.items()]
        leave = (
            [st.mean(delta[:i] + delta[i + 1 :]) for i in range(len(delta))]
            if len(delta) > 1
            else []
        )
        blocks.append(
            dict(
                arm=arm,
                **score,
                target_mean=st.mean(score.values()),
                candidate_minus_arm=st.mean(delta),
                min_leave_one_target=min(leave, default=None),
                max_leave_one_target=max(leave, default=None)
            )
        )
    evaluate.write(out / "target_blocks.csv", blocks)


def compare_previous(work, out):
    old = {
        (r["engine"], r["receptor"], r["compound"], r["seed"]): r["output_sha256"]
        for r in extra.rows(PRIOR / "runs.csv")
    }
    q = extra.rows(out / "runs.csv")
    hashes = {}
    for arm in ARMS[:-1]:
        subset = [r for r in q if r["stage"] == "nominal" and r["engine"] == arm]
        assert len(subset) == 140
        assert all(
            r["output_sha256"] == old[arm, r["receptor"], r["compound"], r["seed"]] for r in subset
        )
        hashes[arm] = len(subset)
    return hashes


def metrics(name, out):
    orig_cells = evaluate.cells
    orig_source = verify.SOURCE
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        run.prepare(work)
        extract(HERE / name / "raw.tar.xz", work)
        evaluate.ENGINES = ARMS
        evaluate.STAGES = ("nominal", "default") if name == "frozen" else ("nominal",)
        if name in ("converse", "returned"):
            evaluate.ENGINES = ("candidate",)
        if name == "extension":
            evaluate.cells = lambda stage: extra.cells(work)
            verify.SOURCE = work
            shutil.copyfile(orig_source / "sources.json", work / "sources.json")
            for r in extra.rows(work / "panel.csv"):
                assert (
                    run.digest(work / "prepared" / (r["compound"] + ".pdbqt")) == r["pdbqt_sha256"]
                )
            shutil.copyfile(work / "panel.csv", out / "panel.csv")
        try:
            evaluate.analyze(work, out)
            receipt = verify.independent(work, out)
            if name == "frozen":
                receipt["prior_identical_native_pools"] = compare_previous(work, out)
            if name == "extension":
                historical = {r["scaffold"] for r in extra.rows(orig_source / "panel.csv")}
                novel = {r["scaffold"] for r in extra.rows(work / "panel.csv")}
                receipt.update(
                    extension_scaffolds=len(novel),
                    exact_shared_scaffolds=len(historical & novel),
                    historical_scaffolds=len(historical),
                )
            elif name in ("converse", "returned"):
                receipt["role"] = name + " control, executed in the native runner's candidate slot"
            builds = json.loads((HERE.parent / "transition_round/builds.json").read_text())[
                "versions"
            ]
            for role in evaluate.ENGINES:
                expected = (
                    builds[role]
                    if role != "candidate"
                    else json.loads(
                        (
                            HERE.parent
                            / "round_search_nov29"
                            / (
                                "converse-build.json"
                                if name == "converse"
                                else "candidate-build.json"
                            )
                        ).read_text()
                    )
                )
                if name == "returned":
                    observed = json.loads((work / "wrapper_identity.json").read_text())
                    assert observed["native_sha256"] == builds["preimage"]["binary_sha256"]
                    assert observed["source_tree"] == builds["preimage"]["src_tree"]
                    assert observed["injected_flags"] == ["--separate_hunt_chain"]
                    expected = {"binary_sha256": run.digest(HERE / "return-both.sh")}
                    assert expected["binary_sha256"] == observed["wrapper_sha256"]
                for f in (work / "outputs" / role).glob("*/*.json"):
                    meta = json.loads(f.read_text())
                    assert meta["binary_sha256"] == expected["binary_sha256"]
            put(out / "verification.json", receipt)
            pairs = seed_directions(out, out)
            grouped_metrics(out, pairs)
        finally:
            evaluate.cells = orig_cells
            verify.SOURCE = orig_source


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--pack",
        type=Path,
        nargs=4,
        metavar=("FROZEN_WORK", "EXTRA_WORK", "CONVERSE_WORK", "RETURN_WORK"),
    )
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    if args.pack:
        pack(*args.pack)
    for name in ("frozen", "extension", "converse", "returned"):
        with tempfile.TemporaryDirectory() as d:
            out = HERE / name if args.write else Path(d)
            metrics(name, out)
            if not args.write:
                for f in out.iterdir():
                    assert f.read_bytes() == (HERE / name / f.name).read_bytes(), f
            print(name, (out / "verification.json").read_text())

    groups = [
        (PRIOR, "preimage"),
        (HERE / "frozen", "candidate"),
        (HERE / "converse", "candidate"),
        (HERE / "returned", "candidate"),
    ]
    lookup = []
    for directory, arm in groups:
        lookup.append(
            {
                (r["target"], r["assay"], r["receptor"], r["stronger"], r["weaker"]): r
                for r in extra.rows(directory / "pairs.csv")
                if r["stage"] == "nominal" and r["engine"] == arm and Decimal(r["fold"]) >= 3
            }
        )
    assert len(lookup[0]) == 187 and all(table.keys() == lookup[0].keys() for table in lookup)
    records = []
    for key in sorted(lookup[0]):
        record = dict(zip(("target", "assay", "receptor", "stronger", "weaker"), key))
        credits, margins = [], []
        for table, arm in zip(lookup, ("input", "candidate", "converse", "returned")):
            pair = table[key]
            credits.append(Decimal(pair["credit"]))
            margins.append(Decimal(pair["weaker_minus_stronger"]))
            record[arm + "_credit"] = credits[-1]
            record[arm + "_margin"] = margins[-1]
        record["credit_interaction"] = credits[0] - credits[1] - credits[2] + credits[3]
        record["margin_interaction"] = margins[0] - margins[1] - margins[2] + margins[3]
        records.append(record)
    with tempfile.TemporaryDirectory() as d:
        output = (HERE if args.write else Path(d)) / "factorial_pairs.csv"
        evaluate.write(output, records)
        if not args.write:
            assert output.read_bytes() == (HERE / output.name).read_bytes()
