"""Native source contrasts on the complete, preregistered primary seed. Unit of bootstrap = target."""
import argparse
import csv
from collections import defaultdict
from pathlib import Path
import numpy as np

CONTRASTS = (("parent","early"),("smooth_off","smooth"),("bfgs_pre","bfgs"),("de","blind"),("de","scout"))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("cells",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--seed",type=int,default=410017)
    p.add_argument("--resamples",type=int,default=2000)
    args=p.parse_args()
    groups=defaultdict(dict)
    for row in csv.DictReader(args.cells.open()):
        if row["regime"]=="nominal" and int(row["seed"])==args.seed:
            if row["task_id"] in groups[row["engine"]]:
                raise ValueError("Duplicate primary cell")
            groups[row["engine"]][row["task_id"]]=row
    rows=[]
    for baseline,candidate in CONTRASTS:
        controls,treated=groups[baseline],groups[candidate]
        if not controls or set(controls)!=set(treated):
            raise ValueError(f"Incomplete paired support for {baseline}/{candidate}")
        for field in ("top1_A","oracle_A","regret_A"):
            per_target=defaultdict(list)
            for tid in controls:
                a,b=controls[tid],treated[tid]
                if a["status"]==b["status"]=="ok" and a[field] and b[field]:
                    per_target[a["target"]].append(float(b[field])-float(a[field]))
            deltas=np.array([v for vals in per_target.values() for v in vals])
            means=np.array([np.mean(per_target[t]) for t in sorted(per_target)])
            rng=np.random.default_rng(20261129)
            ci=np.quantile(rng.choice(means,size=(args.resamples,len(means))).mean(axis=1),[.025,.975])
            rows.append(dict(baseline=baseline,candidate=candidate,metric=field,paired_task_count=len(controls),valid_tasks=len(deltas),
                             valid_targets=len(means),target_equal_delta_A=means.mean(),bootstrap_lower_A=ci[0],bootstrap_upper_A=ci[1],
                             improved_tasks=int((deltas < -1e-6).sum()),worsened_tasks=int((deltas>1e-6).sum()),
                             tied_tasks=int((np.abs(deltas)<=1e-6).sum())))
    with args.out.open("w") as stream:
        w=csv.DictWriter(stream,fieldnames=rows[0],lineterminator="\n")
        w.writeheader();w.writerows(rows)


if __name__=="__main__":
    main()
