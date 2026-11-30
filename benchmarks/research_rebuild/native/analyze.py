"""Recalculate errors and rankings from native logs and receptor-frame coordinates."""
import argparse
from collections import defaultdict
import csv
import gzip
import io
from itertools import combinations
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import kendalltau, spearmanr

from run import ARMS, D100, panel_run, sha
import evaluate_poses as ep


def write(frame, path):
    b = frame.to_csv(index=False, lineterminator="\n").encode()
    path.write_bytes(gzip.compress(b, mtime=0) if path.suffix == ".gz" else b)


def fixed_rmsd(coords, refs):
    return np.sqrt(np.square(refs - coords).sum(axis=2).mean(axis=1).min())


def report(work, dest):
    cells, modes, affinities = [], [], []
    counts = {}
    for sub in ("upstream_counters","upstream_counters_repeat"):
        for cert in panel_run.rows(D100 / sub / "certification.csv"):
            if cert["status"]!="certified" or cert["stock_pose_sha256"]!=cert["observer_pose_sha256"]:
                raise ValueError("Invalid upstream count certification")
            counts[(cert["engine"],cert["task_id"],int(cert["seed"]))] = cert
    for path in sorted((work / "raw").glob("*.json")):
        r = json.loads(path.read_text())
        pose = path.with_suffix(".pdbqt")
        if r["pose_sha256"] != (sha(pose) if pose.exists() else None) or sha(path.with_suffix(".log")) != r["log_sha256"]:
            raise ValueError("Corrupt native output " + path.name)
        for name, identity in r["inputs"].items():
            if sha(work / "inputs" / name) != identity:
                raise ValueError(name)
        t = r["task"]
        if r["regime"] == "affinity":
            all_scores = [] if r["status"] != "ok" else [
                float(l.split()[3]) for l in pose.read_text().splitlines() if l.startswith("REMARK VINA RESULT:")]
            observations = t.get("observations", [dict(protocol_group="primary", pH="", Kd_nM=t.get("value_nM"))])
            for obs in observations:
                affinities.append(dict(target=t["target"], assay=t["assay"], endpoint=t["endpoint"], compound=t["compound"],
                    pH=obs["pH"], method=obs["protocol_group"], receptor=t["task_id"][:4], seed=r["seed"],
                    engine=r["arm"], scaffold=t.get("scaffold",""), value_nM=float(obs["Kd_nM"]),
                    top_score=all_scores[0] if all_scores else None, status=r["status"],
                    cpu_s=r["cpu_s"], wall_s=r["wall_s"], peak_rss_kib=r["peak_rss_kib"], **r["counters"]))
            continue
        receipt = dict(r, engine=r["arm"], task_id=t["task_id"], pose=pose.name)
        cert=counts.get((r["arm"],t["task_id"],r["seed"]))
        if cert and r["regime"]=="nominal":
            if r["pose_sha256"]!=cert["stock_pose_sha256"] or r["binary_sha256"]!=cert["stock_elf_sha256"]:
                raise ValueError("Cannot attribute observer counts to a different output")
            receipt["counters"]={k:int(cert[k]) for k in ("hunt_evals","second_evals","explicit_evals")}
        cell, ranks = ep.evaluate_row(receipt, t, work / "inputs", work / "raw", fixed_rmsd)
        cells.append(cell)
        modes.extend(ranks)
    live = pd.DataFrame(cells)
    ranks = pd.DataFrame(modes)
    write(live, dest / "cells.csv.gz")
    write(ranks, dest / "ranks.csv.gz")
    af = pd.DataFrame(affinities)
    join = ["engine","regime","task_id","seed"]
    old = pd.read_csv(D100 / "structural/results/cells.csv.gz")
    old = old[(old.regime=="nominal") & (old.seed==410017) & old.engine.isin(["official","parent","stable"])]
    # On overlapping cells the fresh binary must reproduce its historical pool geometry.
    repeated = old.merge(live, on=join, suffixes=("_old","_new"))
    if len(repeated)!=36 or not np.allclose(repeated.top1_A_old,repeated.top1_A_new,rtol=0,atol=1e-10):
        raise ValueError("Unexpected historical control replay")
    old_ranks = pd.read_csv(D100 / "structural/results/ranks.csv.gz").merge(old[join], on=join)
    both = old_ranks.merge(ranks,on=join+["rank"],suffixes=("_old","_new"))
    if not np.allclose(both.rmsd_A_old,both.rmsd_A_new,rtol=0,atol=1e-10) or not np.array_equal(both.score_old,both.score_new):
        raise ValueError("Different score or geometry on archived overlap")
    if len(both)!=int(repeated.modes_new.sum()) or not np.array_equal(repeated.modes_old,repeated.modes_new):
        raise ValueError("Different historical pool lengths")
    for idx,row in old.iterrows():
        cert=counts.get((row.engine,row.task_id,int(row.seed)))
        if cert:
            for k in ("hunt_evals","second_evals","explicit_evals"):
                old.loc[idx,k]=int(cert[k])
    # For the whole-panel control cost, use the original single-host cohort throughout.
    all_cells = pd.concat([old,live]).drop_duplicates(join)
    all_ranks = pd.concat([ranks,old_ranks]).drop_duplicates(join+["rank"])
    cohorts = dict(whole_panel=all_cells[(all_cells.seed==410017)&(all_cells.regime=="nominal")&(all_cells.target!="FOLR1")],
        category_sentinels=live[(live.task_id.isin(live.loc[live.seed==410029,"task_id"]))&(live.regime=="nominal")&(live.target!="FOLR1")],
        folr1_nominal=live[(live.target=="FOLR1")&(live.regime=="nominal")],folr1_native=live[live.regime=="native"])
    expected = {"whole_panel":310, "category_sentinels":24,"folr1_nominal":2,"folr1_native":1}
    stats, contrasts, strata, individual = [], [], [], []
    fields = ["top1_A","best3_A","best5_A","oracle_A","regret_A","cpu_s","wall_s","peak_rss_kib",
              "hunt_evals","second_evals","explicit_evals","top1_hit","pool_hit","hard_clash_top1","severe_top1"]
    for name, cohort in cohorts.items():
        common = cohort.groupby(["task_id","seed"]).modes.min().rename("common_k").reset_index()
        active = all_ranks.merge(cohort[join],on=join).merge(common,on=["task_id","seed"])
        common_best = active[active["rank"]<=active.common_k].groupby(join).rmsd_A.min().rename("common_oracle_A")
        cohort=cohort.merge(common_best,on=join,how="left")
        for arm, rows in cohort.groupby("engine"):
            if len(rows)!=expected[name]: raise ValueError((name,arm,len(rows)))
            bytarget=rows.groupby("target")[fields+["common_oracle_A"]].mean()
            summary=dict(cohort=name,engine=arm,attempted=len(rows),valid=int((rows.status=="ok").sum()),
                         empty=int((rows.status=="empty").sum()),failed=int((~rows.status.isin(["ok","empty"])).sum()),
                         targets=len(bytarget),severe_count=int(rows.severe_top1.sum()),hit_count=int(rows.top1_hit.sum()),
                         min_modes=int(rows.modes.min()),max_modes=int(rows.modes.max()),max_rss_kib=int(rows.peak_rss_kib.max()))
            for k in fields+["common_oracle_A"]:
                summary["target_mean_"+k]=bytarget[k].mean()
                summary["task_mean_"+k]=rows[k].mean()
            for q in (0.25,0.5,0.75,0.90,0.95):
                summary["task_p"+str(round(q*100))+"_A"]=rows.top1_A.quantile(q)
            stats.append(summary)
            for split in ("family","task_type","split"):
                for val, sub in rows.groupby(split):
                    strata.append(dict(cohort=name,engine=arm,field=split,value=val,n=len(sub),
                        **sub.groupby("target")[["top1_A","oracle_A","regret_A"]].mean().mean().to_dict()))
        for other in ("official","parent","stable","iid"):
            paired=cohort[cohort.engine=="halton"].merge(cohort[cohort.engine==other],
                on=["task_id","seed","target"],suffixes=("_h","_b"))
            for field in ("top1_A","oracle_A","regret_A","common_oracle_A"):
                paired[field]=paired[field+"_h"]-paired[field+"_b"]
            d=paired.groupby("target")[["top1_A","oracle_A","regret_A","common_oracle_A"]].mean()
            rng=np.random.default_rng(410017)
            samples=d.to_numpy()[rng.integers(len(d),size=(5000,len(d)))].mean(axis=1)
            row=dict(cohort=name,reference=other,cells=len(paired),targets=len(d),
                     improved=int((paired.top1_A < -1e-9).sum()),worse=int((paired.top1_A > 1e-9).sum()))
            for i,field in enumerate(d):
                row[field]=d[field].mean()
                if len(d)>1:
                    row[field+"_lo"],row[field+"_hi"]=np.quantile(samples[:,i],[.025,.975])
            contrasts.append(row)
            for item in paired[["target","task_id","seed",*d.columns]].to_dict("records"):
                individual.append(dict(cohort=name,reference=other,**item))
    write(pd.DataFrame(stats),dest/"summary.csv")
    write(pd.DataFrame(contrasts),dest/"contrasts.csv")
    write(pd.DataFrame(individual),dest/"paired.csv.gz")
    write(pd.DataFrame(strata),dest/"strata.csv")
    # Compute actual chemical series for newly prepared folates.
    from diagnostics import diagnostics
    diagnostics(work,dest)
    scaffolds = pd.read_csv(dest/"folate_scaffolds.csv").set_index("compound").scaffold
    mask = af.target == "FOLR1"
    af.loc[mask,"scaffold"] = af.loc[mask,"compound"].map(scaffolds)
    write(af, dest / "affinity_seeds.csv.gz")
    study_affinity(af,dest)


def study_affinity(af,dest):
    group = ["target","assay","endpoint","pH","method","receptor","engine"]
    molecules = af.groupby(group+["scaffold","compound","value_nM"],dropna=False).agg(
        score=("top_score","median"), completed=("top_score","count")).reset_index()
    if not (molecules.completed==2).all(): raise ValueError("Incomplete affinity seeds")
    write(molecules,dest/"affinity_compounds.csv")
    metrics, pairs = [], []
    for label,cols in (("assay",group),("scaffold",group+["scaffold"])):
        for key,sub in molecules.groupby(cols,dropna=False):
            meta=dict(zip(cols,key)); x=sub.value_nM; y=sub.score
            rho,tau=(spearmanr(x,y).statistic,kendalltau(x,y,variant="b").statistic) if x.nunique()>1 and y.nunique()>1 else (None,None)
            correct=0; eligible=0
            for one,two in combinations(sub.itertuples(),2):
                if one.value_nM==two.value_nM: continue
                strong,weak=sorted([one,two],key=lambda r:r.value_nM)
                ratio=weak.value_nM/strong.value_nM
                delta=round(weak.score-strong.score,7)
                if ratio>=3:
                    eligible+=1;correct+=1 if delta>0 else 0.5 if delta==0 else 0
                if label=="assay":
                    pairs.append(dict(**meta,strong=strong.compound,weak=weak.compound,ratio=ratio,
                                      score_weak_minus_strong=delta,eligible=ratio>=3))
            metrics.append(dict(level=label,**meta,n=len(sub),rho=rho,tau_b=tau,correct_3x=correct,pairs_3x=eligible))
    write(pd.DataFrame(metrics),dest/"affinity_assays.csv")
    write(pd.DataFrame(pairs),dest/"affinity_pairs.csv.gz")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("work",type=Path);p.add_argument("out",type=Path)
    args=p.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    report(args.work,args.out)
