"""Combine stage counts on certified coordinates while retaining separately measured host costs."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import pandas as pd

STAGES = ["hunt_evals","second_evals","explicit_evals"]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for s in ("merge","report","adjudication","output"):
        p.add_argument(s,type=Path)
    a=p.parse_args()
    inventory=pd.read_csv(a.merge/"inventory.csv.gz")
    stock=pd.read_csv(a.merge/"attempts.csv.gz").set_index("attempt").loc[
        inventory.primary_attempt.dropna().astype(int)]
    new=pd.read_csv(a.report/"new_work.csv")
    meta=json.loads((a.report/"summary.json").read_text())
    host=meta["local_host"]
    machine={k:v for k,v in host.items() if k not in ("run_id","run_attempt","commit")}
    tag=sha256(json.dumps(machine,sort_keys=True,separators=(",",":")).encode()).hexdigest()[:20]
    new=new.assign(instance=host["instance"],cohort=host["provider"]+":"+tag)
    frame=pd.concat([stock,new],ignore_index=True)
    if frame.key.duplicated().any() or len(frame)!=meta["merged_observed"]:
        raise ValueError("One first attempt per science key required")
    obs=pd.read_csv(a.adjudication).set_index("stock_key")
    for i,r in frame[frame.engine.isin(("official","parent")) & frame.status.eq("ok")].iterrows():
        if r.key not in obs.index:
            raise ValueError(f"Missing observer plan entry {r.key}")
        c=obs.loc[r.key]
        if (c.status in ("prior_certified","certified") and c.stock_pose_sha256==r.pose_sha256
                and c.observer_pose_sha256==r.pose_sha256):
            frame.loc[i,STAGES]=c[STAGES].astype(float).to_numpy()
        else:
            frame.loc[i,STAGES]=np.nan
    frame["eg_valid"] = frame.status.eq("ok") & frame[STAGES].notna().all(axis=1)
    frame["total_eg"] = frame[STAGES].sum(axis=1,min_count=3)
    a.output.mkdir(parents=True,exist_ok=True)
    controls=[]
    for keys,g in frame.groupby(["seed","engine"]):
        valid=g[g.eg_valid]
        row=dict(seed=keys[0],engine=keys[1],attempted=len(g),completed=int(g.status.eq("ok").sum()),
                 count_certified=len(valid))
        for field in STAGES+["total_eg"]:
            row["mean_"+field]=valid[field].mean()
            row["total_"+field]=int(valid[field].sum()) if len(valid) else None
        controls.append(row)
    work = pd.DataFrame(controls)
    for field in STAGES+["total_eg"]:
        work["total_"+field] = work["total_"+field].astype("Int64")
    work.to_csv(a.output/"stage_work.csv",index=False,float_format="%.9g")
    times=[]
    for keys,g in frame.groupby(["seed","instance","cohort","engine"]):
        valid=g[g.status.eq("ok")]
        times.append(dict(seed=keys[0],instance=keys[1],cohort=keys[2],engine=keys[3],
                          attempts=len(g),completed=len(valid),cpu_all_s=g.cpu_s.sum(),sum_job_wall_all_s=g.wall_s.sum(),
                          max_job_peak_rss_kib=g.peak_rss_kib.max(),mean_valid_cpu_s=valid.cpu_s.mean(),
                          median_valid_cpu_s=valid.cpu_s.median(),mean_valid_job_wall_s=valid.wall_s.mean(),
                          median_valid_job_wall_s=valid.wall_s.median()))
    pd.DataFrame(times).to_csv(a.output/"cost_by_host.csv",index=False,float_format="%.9g")


if __name__=="__main__":
    main()
