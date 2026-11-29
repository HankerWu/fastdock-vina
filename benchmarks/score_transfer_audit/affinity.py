"""Native and fixed-topology affinity rankings on the identical 9 frozen strata."""

import argparse
from collections import defaultdict
from decimal import Decimal
from itertools import combinations
import json
from pathlib import Path
import runpy
import statistics
import tarfile

import numpy as np
from scipy.stats import kendalltau, spearmanr

from common import (
    BENCH,
    atom_lines,
    blocks,
    coordinate_id,
    digest,
    model_score,
    read,
    rescore,
    timed,
    write,
)

OLD = BENCH / "cumulative/affinity/results/raw.tar.xz"
DEPLOYED = BENCH / "fork_round/affinity/raw_candidate.tar.xz"
ORIGINAL = BENCH / "geometry_comparison/affinity"
FREEZE = runpy.run_path(str(BENCH / "cumulative/affinity/run.py"))


def sources(candidate):
    # Keep each actual source identity even when its PDBQT bytes repeat.
    return [
        (OLD, {"official": "8eb4040", "parent": "05ec6ed", "candidate": "5847b1b"}),
        (DEPLOYED, {"candidate": "1c672a8"}),
        (candidate, {"candidate": "research"}),
    ]


def parse_sources(candidate):
    groups = defaultdict(list)
    for source, labels in sources(candidate):
        with tarfile.open(source) as t:
            for member in t.getmembers():
                bits = Path(member.name).parts
                if (
                    len(bits) != 4
                    or bits[1] not in labels
                    or bits[2] != "nominal"
                    or not bits[3].endswith(".json")
                ):
                    continue
                rec = json.load(t.extractfile(member))
                assert rec["valid"] and rec["exit_status"] == 0
                data = t.extractfile(member.name[:-5] + ".pdbqt").read()
                assert digest(data) == rec["output_sha256"]
                model = next(blocks(data.decode()))
                assert model_score(model) == rec["top_score"]
                row = dict(
                    source=labels[bits[1]],
                    receptor=rec["receptor"],
                    compound=rec["compound"],
                    seed=int(rec["seed"]),
                    released=rec["top_score"],
                    id=coordinate_id(model),
                    pool_sha256=rec["output_sha256"],
                    binary_sha256=rec["binary_sha256"],
                )
                groups[rec["receptor"], rec["compound"]].append((row, model))
    assert len(groups) == 70
    assert all(len(rows) == 10 for rows in groups.values())
    return groups


def describe(meta, xs, ys):
    for label, values in (
        ("heavy_atoms", [r["heavy_atoms"] for r in meta]),
        ("formal_charge", [r["formal_charge"] for r in meta]),
        ("torsions", [r["torsions"] for r in meta]),
    ):
        for target, z in (("pK", xs), ("predicted_strength", ys)):
            yield (
                label + "_vs_" + target,
                float(spearmanr(values, z).statistic)
                if len(set(values)) > 1 and len(set(z)) > 1
                else None,
            )


def aggregate(rows, fields, kind, pair_rows):
    groups = defaultdict(list)
    for r in rows:
        groups[tuple(r[k] for k in fields)].append(r)
    out = []
    for key, data in sorted(groups.items()):
        info = dict(zip(fields, key, strict=True))
        valid = [r for r in data if r["score"] is not None]
        xs = [-np.log10(float(r["value_nM"]) * 1e-9) for r in valid]
        ys = [-r["score"] for r in valid]
        pairs = []
        for a, b in combinations(
            sorted(data, key=lambda r: (Decimal(r["value_nM"]), r["compound"])), 2
        ):
            fold = Decimal(b["value_nM"]) / Decimal(a["value_nM"])
            if fold < 3:
                continue
            gap = (
                None
                if a["score"] is None or b["score"] is None
                else b["score"] - a["score"]
            )
            credit = None if gap is None else 1 if gap > 0 else 0 if gap < 0 else 0.5
            pairs.append(
                dict(
                    **info,
                    stronger=a["compound"],
                    weaker=b["compound"],
                    fold=float(fold),
                    gap=gap,
                    credit=credit,
                    same_scaffold=a["scaffold"] == b["scaffold"],
                )
            )
        if kind == "strata":
            pair_rows.extend(pairs)
        eligible = len(set(xs)) > 1 and len(set(ys)) > 1
        out.append(
            dict(
                **info,
                planned=len(data),
                scored=len(valid),
                rho=float(spearmanr(xs, ys).statistic) if eligible else None,
                tau_b=float(kendalltau(xs, ys).statistic) if eligible else None,
                pairs_planned=len(pairs),
                pairs_scored=sum(r["credit"] is not None for r in pairs),
                correct=sum(r["credit"] for r in pairs if r["credit"] is not None),
                **dict(describe(valid, xs, ys)),
            )
        )
    return out


def analyze(rows):
    groups = defaultdict(list)
    labels = (
        "source",
        "target",
        "assay",
        "endpoint",
        "receptor",
        "compound",
        "scaffold",
        "value_nM",
        "heavy_atoms",
        "torsions",
        "formal_charge",
    )
    for r in rows:
        groups[tuple(r[k] for k in labels)].append(r)
    compounds = []
    for key, seeds in sorted(groups.items()):
        assert sorted(r["seed"] for r in seeds) == [89513, 89527]
        for method in ("released", "vina_self", "vinardo_self"):
            scores = [r.get(method) for r in seeds]
            value = (
                statistics.mean(scores) if all(x is not None for x in scores) else None
            )
            compounds.append(
                dict(zip(labels, key, strict=True), method=method, score=value)
            )
    fields = ("source", "method", "target", "assay", "endpoint", "receptor")
    pairs = []
    strata = aggregate(compounds, fields, "strata", pairs)
    scaffolds = aggregate(compounds, fields + ("scaffold",), "scaffolds", [])
    return compounds, strata, pairs, scaffolds


def run(work, out, probe, candidate):
    FREEZE["prepare"](work)
    prep = work / "prepared"
    labels = {(r["target"], r["compound"]): r for r in FREEZE["load_panel"]()}
    groups = parse_sources(candidate)
    all_rows, receipts = [], []
    for (receptor, compound), pack in sorted(groups.items()):
        box = {}
        for l in (prep / (receptor + ".box")).read_text().splitlines():
            key, val = l.split("=")
            box[key.strip()] = float(val)
        lig = prep / (compound + ".pdbqt")
        desc = next(
            x for x in lig.read_text().splitlines() if x.startswith("TORSDOF")
        ).split()[1]
        heavy = sum(
            l.split()[-1] not in ("H", "HD") for l in atom_lines(lig.read_text())
        )
        key = receptor + "_" + compound
        models = {r["id"]: m for r, m in pack}
        values, jobs = rescore(
            work / "scores" / key,
            probe,
            key,
            prep / (receptor + ".pdbqt"),
            lig,
            [box["center_" + k] for k in "xyz"],
            [box["size_" + k] for k in "xyz"],
            models,
        )
        receipts.extend(jobs)
        target = next(t for t, states in FREEZE["STATES"].items() if receptor in states)
        meta = labels[target, compound]
        for r, m in pack:
            all_rows.append(
                dict(
                    **r,
                    **{
                        k: meta[k]
                        for k in (
                            "target",
                            "assay",
                            "endpoint",
                            "scaffold",
                            "value_nM",
                            "formal_charge",
                        )
                    },
                    heavy_atoms=heavy,
                    torsions=int(desc),
                    **{k: v for k, v in values[r["id"]].items() if k != "id"},
                )
            )
    compounds, strata, pairs, scaffolds = analyze(all_rows)
    # The three unchanged baselines must reproduce the published assay and compound records.
    originals = read(BENCH / "fork_round/affinity/ligands.csv")
    official = {
        (r["engine"], r["assay"], r["receptor"], r["compound"]): float(r["score"])
        for r in originals
        if r["stage"] == "nominal"
    }
    mapping = {
        "8eb4040": "official",
        "05ec6ed": "parent",
        "1c672a8": "candidate",
        "5847b1b": "stable",
    }
    for r in compounds:
        if r["method"] == "released" and r["source"] in mapping:
            expected = official[
                mapping[r["source"]], r["assay"], r["receptor"], r["compound"]
            ]
            assert abs(r["score"] - expected) < 1e-10
    for name, data in (
        ("first_poses", all_rows),
        ("compounds", compounds),
        ("strata", strata),
        ("pairs", pairs),
        ("scaffolds", scaffolds),
    ):
        write(out / (name + ".csv"), data)
    return receipts


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("probe", "candidate_archive", "work", "out"):
        p.add_argument(key, type=Path)
    a = p.parse_args()
    w, o, b, c = (
        a.work.resolve(),
        a.out.resolve(),
        a.probe.resolve(strict=True),
        a.candidate_archive.resolve(strict=True),
    )
    timed(lambda: run(w, o, b, c), w, o)
