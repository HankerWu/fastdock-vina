"""Independently check split membership, train-only affine fits, test ranks and errors."""
import argparse
import csv
import gzip
import math
from pathlib import Path
import statistics
import subprocess
import sys
import tempfile
from collections import defaultdict

from scipy.stats import kendalltau, spearmanr

HERE = Path(__file__).resolve().parent
CTX = ("cohort","budget","receptor","arm")
KEY = ("protocol","fold","assay_id",*CTX)


def rows(path):
    with (gzip.open(path,"rt") if path.suffix==".gz" else path.open()) as f:
        return list(csv.DictReader(f))


def eq(a,b):
    if not math.isclose(float(a),float(b),rel_tol=1e-6,abs_tol=1e-7):
        raise ValueError(("Metric mismatch",a,b))


def group(records):
    groups=defaultdict(list)
    for r in records:
        groups[tuple(r[k] for k in KEY)].append(r)
    return groups


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,default=HERE.parent)
    args=p.parse_args()
    base=args.source.resolve()
    joined=rows(base/"split_membership.csv")
    assigned={(r["protocol"],r["fold"],r["measurement_id"]):r["role"] for r in joined}
    global_roles=defaultdict(lambda:defaultdict(set))
    for r in joined:
        global_roles[r["protocol"],r["fold"]][r["role"]].add(r["ligand_id"])
    for rs in global_roles.values():
        if rs["test"] & rs["train"]:
            raise ValueError("Train/test global molecule leakage")
    ms={r["measurement_id"]:r for r in rows(base/"measurements.csv")}
    ligand_scores={}
    files=("native/results/compounds.csv.gz","native/folr2_transfer/results/core_compounds.csv")
    for f in files:
        for r in rows(base/f):
            assay=r["assay"] if r["target"]=="BACE1" else "WIBOWO-"+r["target"]+"-"+r["pH"]+"-direct"
            identity=assay+"/"+r["compound"]
            if identity in ms:
                ligand_scores[tuple(r[k] for k in CTX),identity]=float(r["median_score"])
    dest=HERE/"results"
    fits=group(rows(dest/"calibration_fits.csv.gz"))
    pts=group(rows(dest/"test_points.csv.gz"))
    pairs=group(rows(dest/"test_pairs.csv.gz"))
    metrics=group(rows(dest/"metrics.csv.gz"))
    for key,records in metrics.items():
        if len(records)!=1 or len(fits[key])!=1:
            raise ValueError("Duplicate stratum")
        metric=records[0]
        fit=fits[key][0]
        train_ids=fit["train_measurement_ids"].split("|") if fit["train_measurement_ids"] else []
        selected=pts[key]
        frozen=[r for r in joined if (r["protocol"],r["fold"],r["assay_id"])==key[:3]]
        test_ids={r["measurement_id"] for r in frozen if r["role"]=="test"}
        expected_train={r["measurement_id"] for r in frozen if r["role"]=="train"}
        if test_ids!={r["measurement_id"] for r in selected} or set(train_ids)!=expected_train:
            raise ValueError("Published membership differs from frozen test/train")
        x=[]; y=[]
        for r in selected:
            ident=r["measurement_id"]
            eq(r["score"],ligand_scores[key[3:],ident])
            eq(r["pK"],ms[ident]["p_value"])
            x.append(-float(r["score"]))
            y.append(float(r["pK"]))
        if len(set(x))>1 and len(set(y))>1:
            eq(metric["native_spearman"],spearmanr(x,y).statistic)
            eq(metric["native_tau_b"],kendalltau(x,y,variant="b").statistic)
        elif metric["native_spearman"] or metric["native_tau_b"]:
            raise ValueError("Undefined ranks reported")
        if math.comb(len(selected),2)!=len(pairs[key]):
            raise ValueError("Wrong all-pair denominator")
        if fit["fit_status"]=="fit_train_only":
            if key[0] not in ("A","B"):
                raise ValueError("Ineligible calibration")
            xs=[-ligand_scores[key[3:],i] for i in train_ids]
            ys=[float(ms[i]["p_value"]) for i in train_ids]
            slope,intercept=statistics.linear_regression(xs,ys)
            eq(slope,fit["slope_on_negative_score"]); eq(intercept,fit["intercept"])
            err=[]
            for v,r in zip(x,selected):
                predicted=intercept+slope*v
                eq(predicted,r["predicted_pK"])
                err.append(float(r["signed_test_error"]))
            eq(metric["test_pK_mae"],statistics.mean(map(abs,err)))
            eq(metric["test_pK_rmse"],math.sqrt(statistics.mean(e*e for e in err)))
        elif any(r["predicted_pK"] for r in selected):
            raise ValueError("Prediction without train-only calibration")
        unequal=threefold=0
        directions=separated=0.
        for r in pairs[key]:
            a=key[2]+"/"+r["ligand_a"]; b=key[2]+"/"+r["ligand_b"]
            if assigned[key[0],key[1],a]!="test" or assigned[key[0],key[1],b]!="test":
                raise ValueError("Non-test pair")
            dx=ligand_scores[key[3:],a]-ligand_scores[key[3:],b]
            dy=float(ms[b]["p_value"])-float(ms[a]["p_value"])
            eq(dx,r["raw_score_A_minus_B"]); eq(dy,r["observed_delta_pK_B_minus_A"])
            if dy==0:
                if r["native_rank_credit"]: raise ValueError("Experimental tie counted in directions")
                continue
            correct=0.5 if dx==0 else float(dx*dy>0)
            eq(correct,r["native_rank_credit"])
            directions+=correct; unequal+=1
            if abs(dy)>=math.log10(3)-1e-7:
                threefold+=1; separated+=correct
        eq(unequal,metric["all_unequal_pairs"]); eq(threefold,metric["threefold_pairs"])
        if unequal: eq(directions/unequal,metric["all_unequal_accuracy"])
        if threefold: eq(separated/threefold,metric["threefold_accuracy"])
    if any(k[0] not in ("A","B","D") for k in metrics):
        raise ValueError("Unexpected series or family evaluation")
    coverage=rows(dest/"coverage.csv")
    if len(coverage)!=len(rows(base/"split_counts.csv")):
        raise ValueError("Incomplete split coverage")
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run([sys.executable,HERE/"evaluate.py","--source",base,"--out",tmp],check=True)
        verified={p.name:p.read_bytes() for p in Path(tmp).iterdir()}
        if verified!={p.name:p.read_bytes() for p in dest.iterdir()}:
            raise ValueError("Recalculated tables differ")
    print(f"Verified {len(coverage)} split-assay rows, {len(metrics)} method strata, "
          f"{sum(map(len,pts.values()))} held-out points and {sum(map(len,pairs.values()))} held-out pairs.")


if __name__=="__main__":
    main()
