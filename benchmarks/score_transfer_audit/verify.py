"""Independently read native logs, raw assay labels, Cartesian identifiers and the reference decompositions."""

import argparse
from collections import defaultdict
import csv
import hashlib
from itertools import combinations
import json
import math
from pathlib import Path
from statistics import mean
import tarfile

from scipy.stats import kendalltau, spearmanr

HERE = Path(__file__).resolve().parent
R = HERE / "results"


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def log_values(archive, path, receipt):
    buf = archive.extractfile(path).read()
    assert hashlib.sha256(buf).hexdigest() == receipt["stdout_sha256"]
    out = {}
    for line in buf.decode().splitlines():
        tokens = line.split()
        if tokens and tokens[0] in ("POSE", "FAILED"):
            i = int(tokens[1])
            out[receipt["input_order"][i]] = (
                tuple(map(float, tokens[2:6])) if tokens[0] == "POSE" else ()
            )
    assert set(out) == set(receipt["input_order"])
    return out


def check_scores(tar, name):
    files = R / name
    book = json.loads((files / "receipts.json").read_text())
    modes = rows(
        files / ("first_poses.csv" if name == "affinity" else "coordinates.csv")
    )
    indexed = {}
    for m in modes:
        key = (
            m["receptor"] + "_" + m["compound"]
            if name == "affinity"
            else m["query"] + "-" + m["receptor"],
            m["id"],
        )
        indexed[key] = m
    checks = 0
    for job in book["launches"]:
        key, s = job["key"], job["scorer"]
        vals = log_values(tar, f"{name}/{key}/{s}.log", job)
        for uid, v in vals.items():
            m = indexed[key, uid]
            assert m[s + "_status"] == ("POSE" if v else "FAILED")
            if v:
                assert v == tuple(
                    float(m[s + "_" + k]) for k in ("fixed", "self", "inter", "intra")
                )
            checks += 1
    assert checks == len(indexed) * 2
    return checks


def structure(tar, name):
    root = R / name
    n = check_scores(tar, name)
    ds = rows(root / "directions.csv")
    allm = rows(root / "coordinates.csv")
    for d in ds:
        g = [
            m
            for m in allm
            if m["query"] == d["query"] and m["receptor"] == d["receptor"]
        ]
        (ref,) = [m for m in g if m["role"] == "reference"]
        g = [m for m in g if m["role"] == "blind"]
        assert len(g) == int(d["blind_total"])
        good = [
            m for m in g if all(m[s + "_status"] == "POSE" for s in ("vina", "vinardo"))
        ]
        score = lambda m: float(m[d["scorer"] + "_fixed"])
        best = min(good, key=lambda m: (score(m), m["id"]))
        assert best["id"] == d["top_id"] and float(best["rmsd"]) == float(d["top_A"])
        assert min(float(m["rmsd"]) for m in good) == float(d["oracle_A"])
        far = min(score(m) for m in good if float(m["rmsd"]) > 5)
        near = [score(m) for m in good if float(m["rmsd"]) <= 2]
        assert math.isclose(
            score(ref) - far, float(d["ref_minus_best_far"]), abs_tol=1e-12
        )
        if near:
            assert math.isclose(
                min(near) - far, float(d["best_near_minus_best_far"]), abs_tol=1e-12
            )
        else:
            assert not d["best_near_minus_best_far"]
    return n


def affinity(tar):
    n = check_scores(tar, "affinity")
    d = R / "affinity"
    panels = rows(HERE.parent / "geometry_comparison/affinity/panel.csv")
    exp = {(m["target"], m["compound"]): float(m["value_nM"]) for m in panels}
    raw = rows(d / "first_poses.csv")
    out = rows(d / "strata.csv")
    for rec in out:
        method = rec["method"]
        scores = defaultdict(list)
        for x in raw:
            if all(x[k] == rec[k] for k in ("source", "receptor", "assay", "target")):
                scores[x["compound"]].append(float(x[method]) if x[method] else None)
        assert all(len(s) == 2 for s in scores.values())
        valid = {k: mean(v) for k, v in scores.items() if all(x is not None for x in v)}
        ligs = sorted(valid, key=lambda lig: exp[rec["target"], lig])
        measured = [exp[rec["target"], lig] for lig in ligs]
        estimated = [valid[lig] for lig in ligs]
        credit = 0
        denominator = 0
        for i, j in combinations(range(len(ligs)), 2):
            if measured[j] >= measured[i] * 3:
                denominator += 1
                credit += (
                    1
                    if estimated[j] > estimated[i]
                    else 0.5
                    if estimated[j] == estimated[i]
                    else 0
                )
        assert denominator == int(rec["pairs_scored"]) and credit == float(
            rec["correct"]
        )
        assert math.isclose(
            spearmanr(measured, estimated).statistic, float(rec["rho"]), abs_tol=1e-12
        )
        assert math.isclose(
            kendalltau(measured, estimated).statistic,
            float(rec["tau_b"]),
            abs_tol=1e-12,
        )
    assert len(out) == 135
    with tarfile.open(d / "candidate_nominal.tar.xz") as a:
        recs = [json.load(a.extractfile(m)) for m in a if m.name.endswith(".json")]
        assert len(recs) == 140
        for rec in recs:
            stem = f"outputs/candidate/nominal/{rec['receptor']}_{rec['compound']}_{rec['seed']}"
            buf = a.extractfile(stem + ".pdbqt").read()
            assert hashlib.sha256(buf).hexdigest() == rec["output_sha256"]
            (one,) = [
                r
                for r in raw
                if r["source"] == "research"
                and r["pool_sha256"] == rec["output_sha256"]
                and r["receptor"] == rec["receptor"]
                and r["compound"] == rec["compound"]
                and int(r["seed"]) == rec["seed"]
            ]
            assert next(
                float(l.split()[3])
                for l in buf.splitlines()
                if l.startswith(b"REMARK VINA RESULT:")
            ) == float(one["released"])
    costs = {
        k: sum(r[k] for r in recs)
        for k in (
            "user_s",
            "sys_s",
            "wall_s",
            "hunt_evals",
            "second_evals",
            "explicit_evals",
        )
    }
    costs["maxrss_kib"] = max(r["maxrss_kib"] for r in recs)
    return n, costs


def verify():
    with tarfile.open(R / "scoring_logs.tar.xz") as tar:
        basic = structure(tar, "structure")
        extended = structure(tar, "extended")
        aff, cost = affinity(tar)
        controls = rows(R / "control/terms.csv")
        receipts = json.loads((R / "control/receipts.json").read_text())["launches"]
        for r, j in zip(controls, receipts, strict=True):
            s = r["scorer"]
            assert j["scorer"] == s and j["key"] == r["query"]
            v = log_values(tar, "control/" + j["key"] + "/" + s + ".log", j)[
                r["cognate_id"]
            ]
            assert (
                v[0] == float(r["fixed_cognate"])
                and v[2] == float(r["inter_cognate"])
                and v[3] == float(r["intra_cognate"])
            )
            assert abs(float(r["intra_delta"])) < 0.007
    return dict(
        coordinate_score_records=basic,
        extended_coordinate_score_records=extended,
        affinity_coordinate_score_records=aff,
        native_candidate_receipts=140,
        reference_controls=len(controls),
        affinity_strata_including_methods=135,
        candidate_cost=cost,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    data = verify()
    out = R / "verification.json"
    if a.write:
        out.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
    else:
        assert data == json.loads(out.read_text())
    print(data)
