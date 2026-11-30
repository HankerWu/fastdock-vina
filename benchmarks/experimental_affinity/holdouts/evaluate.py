"""Evaluate frozen molecule-group holdouts from the two archived process tables."""
import argparse
import csv
import gzip
import hashlib
import io
import itertools
import math
import statistics
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
FIELDS = ("cohort", "budget", "receptor", "arm")
INPUTS = (
    "cohort.sha256", "measurements.csv", "split_membership.csv", "split_counts.csv",
    "within_assay_pairs.csv", "native/protocol.json", "native/results/processes.csv.gz",
    "native/results/measurement_links.csv", "native/folr2_transfer/protocol.json",
    "native/folr2_transfer/results/processes.csv",
)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rows(path):
    with (gzip.open(path, "rt") if path.suffix == ".gz" else path.open()) as f:
        return list(csv.DictReader(f))


def write(path, records):
    header = list(dict.fromkeys(key for record in records for key in record))
    file = io.StringIO()
    w = csv.DictWriter(file, header, lineterminator="\n")
    w.writeheader()
    for r in records:
        w.writerow({k: (f"{v:.10g}" if math.isfinite(v) else "") if isinstance(v, (float, np.floating))
                    else v for k,v in r.items()})
    data = file.getvalue().encode()
    path.write_bytes(gzip.compress(data, mtime=0) if path.suffix == ".gz" else data)


def scores(base, master):
    raw = rows(base / "native/results/processes.csv.gz") + rows(base / "native/folr2_transfer/results/processes.csv")
    links = defaultdict(list)
    for r in rows(base / "native/results/measurement_links.csv"):
        if r["measurement_id"]:
            links[r["target"], r["historical_assay"], r["compound"]].append(r["measurement_id"])
    for m in master.values():
        if m["target"] == "FOLR2" and m["tier"] == "core_direct":
            links[m["target"], "Wibowo_direct_ITC", m["ligand_id"]].append(m["measurement_id"])
    groups = defaultdict(dict)
    for r in raw:
        for identity in links[r["target"], r["assay"], r["compound"]]:
            m = master[identity]
            if m["ligand_id"] != r["compound"] or m["target"] != r["target"]:
                raise ValueError("Source crosswalk disagrees")
            ctx = (m["assay_id"], *[r[k] for k in FIELDS])
            key = (ctx, identity)
            seed = int(r["seed"])
            if seed in groups[key]:
                raise ValueError("Duplicate seed")
            groups[key][seed] = (
                float(r["score"]) if r["status"] == "ok" and int(r["exit_code"]) == 0 and r["score"] else None)
    result = defaultdict(lambda: defaultdict(dict))
    for (ctx, identity), values in groups.items():
        expected = {89513, 89527} if ctx[1] == "archive" else {89513}
        if set(values) != expected:
            raise ValueError(("Missing scheduled seed receipt", ctx, identity))
        valid = [v for v in values.values() if v is not None]
        result[ctx[0]][ctx[1:]][identity] = {
            "score": statistics.median(valid) if len(valid) == len(expected) else None,
            "expected_seeds": len(expected), "successful_seeds": len(valid),
            "seed_min": min(valid) if valid else None, "seed_max": max(valid) if valid else None,
        }
    return result


def midranks(values, weights):
    return weights @ (np.less.outer(values, values) + np.equal.outer(values, values) * 0.5)


def wmean(values, w):
    return np.sum(values * w, axis=1) / w.sum(axis=1)


def assess(test, training, pairs, allow_fit):
    x = np.array([-r["score"] for r in test], dtype=float)
    y = np.array([r["pK"] for r in test], dtype=float)
    tx = np.array([-r["score"] for r in training], dtype=float)
    ty = np.array([r["pK"] for r in training], dtype=float)
    n = len(test)
    fit = {}
    if not allow_fit:
        fit_status = "D_no_cross_target_calibration"
    elif len(tx) < 2:
        fit_status = "fewer_than_two_training_ligands"
    elif np.ptp(tx) == 0:
        fit_status = "constant_training_scores"
    else:
        centered = tx - tx.mean()
        b = np.sum(centered * (ty - ty.mean())) / (centered @ centered)
        a = np.mean(ty) - b * np.mean(tx)
        fit = {"slope_on_negative_score": b, "intercept": a}
        fit_status = "fit_train_only"
    if not n:
        return fit_status, fit, {}, [], []
    rng = np.random.default_rng(94017)
    weights = np.vstack((np.ones(n), rng.multinomial(n, np.full(n, 1/n), size=4096)))
    ai, bi = np.triu_indices(n, k=1)
    xp, yp = x[bi] - x[ai], y[bi] - y[ai]
    sx, sy = np.sign(xp), np.sign(yp)
    credits = (np.sign(xp*yp) + 1) / 2
    direction = sy != 0
    seps, noise, pair_points = [], [], []
    for i, (a,b) in enumerate(zip(ai, bi)):
        key = (test[a]["ligand_id"], test[b]["ligand_id"])
        r = pairs[key]
        if r["status"] != "exact" or abs(float(r["delta_p_B_minus_A"]) - yp[i]) > 2e-7:
            raise ValueError(("Measured pair changed", key))
        sep = r["at_least_threefold"] == "true"
        sa, sb = test[a]["sd_nM"], test[b]["sd_nM"]
        separated_sd = None if sa is None or sb is None else sep and abs(test[a]["nM"]-test[b]["nM"]) > sa+sb
        seps.append(sep)
        noise.append(separated_sd is True)
        fitted = fit["slope_on_negative_score"] * xp[i] if fit else None
        pair_points.append(dict(ligand_a=key[0], ligand_b=key[1], observed_delta_pK_B_minus_A=yp[i],
            independent_first_order_sd=r["independent_error_scale"], raw_score_A_minus_B=xp[i],
            experimental_tie=not direction[i], score_tie=sx[i] == 0, native_rank_credit=credits[i] if direction[i] else None,
            threefold=sep, threefold_and_disjoint_reported_sd=separated_sd, fitted_delta_pK_B_minus_A=fitted,
            fitted_delta_error=fitted-yp[i] if fit else None))
    eligible = np.array(seps, dtype=bool)
    sd_sep = np.array(noise, dtype=bool)
    wp = weights[:,ai] * weights[:,bi]
    results = {}
    def metric(name, table):
        valid = table[1:][np.isfinite(table[1:])]
        lo, hi = np.quantile(valid, [0.025,0.975]) if len(valid) else (None,None)
        results.update({name: table[0], name+"_lo":lo, name+"_hi":hi, name+"_valid_draws":len(valid)})
    with np.errstate(divide="ignore", invalid="ignore"):
        rx, ry = midranks(x,weights), midranks(y,weights)
        rx -= wmean(rx,weights)[:,None]
        ry -= wmean(ry,weights)[:,None]
        metric("native_spearman", (weights*rx*ry).sum(1)/np.sqrt((weights*rx**2).sum(1)*(weights*ry**2).sum(1)))
        metric("native_tau_b", (wp*sx*sy).sum(1)/np.sqrt((wp*sx**2).sum(1)*(wp*sy**2).sum(1)))
        for label, mask in (("all_unequal",direction), ("threefold",eligible), ("threefold_disjoint_sd",sd_sep)):
            results[label+"_pairs"] = int(mask.sum())
            results[label+"_correct"] = credits[mask].sum() if mask.any() else None
            metric(label+"_accuracy",wmean(credits, wp*mask))
        if fit:
            err = fit["intercept"] + fit["slope_on_negative_score"]*x - y
            metric("test_pK_mae",wmean(np.abs(err),weights))
            metric("test_pK_rmse",np.sqrt(wmean(err**2,weights)))
            derr = fit["slope_on_negative_score"]*xp - yp
            for label, mask in (("all",np.ones(len(xp),dtype=bool)),("threefold",eligible)):
                metric(label+"_delta_pK_mae",wmean(np.abs(derr),wp*mask))
                metric(label+"_delta_pK_rmse",np.sqrt(wmean(derr**2,wp*mask)))
    for r in test:
        pred = fit["intercept"] - fit["slope_on_negative_score"]*r["score"] if fit else None
        r.update(predicted_pK=pred, signed_test_error=pred-r["pK"] if fit else None)
    return fit_status, fit, results, test, pair_points


def evaluate(base, out):
    for line in (HERE / "inputs.sha256").read_text().splitlines():
        h, name = line.split("  ",1)
        if digest(base/name) != h:
            raise ValueError("Input hash changed: "+name)
    master = {r["measurement_id"]:r for r in rows(base/"measurements.csv")}
    by_assay = scores(base,master)
    measured_pairs = defaultdict(dict)
    for r in rows(base/"within_assay_pairs.csv"):
        measured_pairs[r["assay_id"]][r["A"],r["B"]] = r
    membership = defaultdict(list)
    for r in rows(base/"split_membership.csv"):
        m = master[r["measurement_id"]]
        if any(r[k] != m[k] for k in ("assay_id", "ligand_id", "tier")):
            raise ValueError("Split identity differs")
        membership[r["protocol"],r["fold"],r["assay_id"]].append(r)
    points, pair_points, fits, coverage, metrics = [], [], [], [], []
    for register in rows(base/"split_counts.csv"):
        protocol,fold,assay = (register[k] for k in ("protocol","fold","assay_id"))
        members = membership[protocol,fold,assay]
        if len(members) != len({r["measurement_id"] for r in members}):
            raise ValueError("Duplicate experimental cell")
        by_role = Counter(r["role"] for r in members)
        if any(int(register[role]) != by_role[role] for role in ("train","test","excluded","unavailable","purged")):
            raise ValueError("Frozen counts changed")
        train = [r for r in members if r["role"] == "train"]
        test = [r for r in members if r["role"] == "test"]
        if {r["ligand_id"] for r in train} & {r["ligand_id"] for r in test}:
            raise ValueError("Ligand identity leak")
        sent = dict(protocol=protocol,fold=fold,assay_id=assay,target=master[members[0]["measurement_id"]]["target"])
        if protocol == "C":
            status = "no_within_target_series_holdout"
        elif protocol == "E":
            status = "no_independent_family"
        elif not test:
            status = ("off_target_fold_or_no_test" if protocol == "D" else
                      "single_component" if by_role["unavailable"] else "no_eligible_test_ligands")
        elif not by_assay[assay]:
            status = "no_four_source_predictions"
        else:
            status = "joined"
        coverage.append(dict(**sent, **{k:int(register[k]) for k in ("train","test","purged","excluded","unavailable","test_pairs_possible")},
            evaluation=status, available_prediction_strata=len(by_assay[assay])))
        if status != "joined":
            continue
        for ctx, score_map in sorted(by_assay[assay].items()):
            meta = dict(**sent, **dict(zip(FIELDS,ctx)))
            ars = {}
            for role, members_of_role in (("train",train),("test",test)):
                selected = []
                for r in sorted(members_of_role,key=lambda q:q["ligand_id"]):
                    m = master[r["measurement_id"]]
                    sc = score_map.get(r["measurement_id"])
                    if r["tier"] not in ("core_direct","secondary_enzyme_Ki","development_triangulated") or m["relation"]!="=":
                        raise ValueError("Ineligible measurement in frozen train/test")
                    if sc is None or sc["score"] is None:
                        continue
                    factor = {"nM":1, "uM":1000, "mM":1e6,"M":1e9}[m["unit"]]
                    nM = float(m["raw_value"])*factor
                    selected.append(dict(measurement_id=r["measurement_id"],ligand_id=r["ligand_id"],tier=r["tier"],
                        endpoint=m["endpoint"],nM=nM,pK=9-math.log10(nM),sd_nM=(
                        float(m["raw_error"])*factor if m["error_kind"]=="SD" else None), **sc))
                ars[role]=selected
            train_used,test_used = ars["train"],ars["test"]
            fit_status,fit,summary,predictions,pair_data=assess(test_used,train_used,measured_pairs[assay],protocol in ("A","B"))
            fits.append(dict(**meta, fit_status=fit_status,n_train=len(train_used),
                train_measurement_ids="|".join(r["measurement_id"] for r in train_used), **fit))
            metrics.append(dict(**meta, tier="|".join(sorted({r["tier"] for r in test})),
                endpoint=master[test[0]["measurement_id"]]["endpoint"],
                planned_train=len(train), scored_train=len(train_used), planned_test=len(test), scored_test=len(test_used),
                test_ranking_status="fewer_than_two" if len(test_used)<2 else (
                    "constant_labels_or_scores" if len({r["pK"] for r in test_used})<2 or len({r["score"] for r in test_used})<2 else "defined"),
                calibration=fit_status,**summary))
            points.extend(dict(**meta,**r) for r in predictions)
            pair_points.extend(dict(**meta,**r) for r in pair_data)
    out.mkdir(exist_ok=True,parents=True)
    for name, records in (("coverage.csv",coverage),("metrics.csv.gz",metrics),("test_points.csv.gz",points),
                            ("test_pairs.csv.gz",pair_points),("calibration_fits.csv.gz",fits)):
        write(out/name,records)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,default=HERE.parent)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    evaluate(a.source,a.out)
