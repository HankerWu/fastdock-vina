"""Compare differential search and its 256-step blind restart on identical paired native jobs."""
import argparse
import collections
import csv
import hashlib
import json
from pathlib import Path
import re
import statistics
import sys

HERE = Path(__file__).resolve().parent


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw",type=Path,required=True,help="Verified/restored job cache containing jobs/")
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--manifest",type=Path,required=True)
    p.add_argument("--data",type=Path,required=True)
    p.add_argument("--repo",type=Path,default=HERE.parents[1])
    args=p.parse_args()
    sys.path.insert(0,str(args.repo/"benchmarks/diverse100"))
    from evaluate_poses import references,models
    sys.path.insert(0,str(args.repo/"benchmarks/receptor_linkage/aurora"))
    from pose_probe import mapped_rmsd
    tasks={t["task_id"]:t for t in csv.DictReader(args.manifest.open())}
    pairs=collections.defaultdict(dict)
    for path in sorted(args.raw.glob("jobs/*/*/receipt.json")):
        r=json.loads(path.read_text())
        if r["engine"] not in ("blind","de"):
            continue
        group=(r["task_id"],r["regime"],r["seed"])
        if r["engine"] in pairs[group]:
            raise ValueError(f"Duplicate case/engine in cache {group}")
        pairs[group][r["engine"]]=r
    rows=[]
    for key, arms in sorted(pairs.items()):
        if set(arms)!={"blind","de"}:
            continue
        blind,de=arms["blind"],arms["de"]
        for field in ("options","ligand_sha256","receptor_sha256","reference_sha256","protocol_sha256"):
            if blind[field]!=de[field]:
                raise ValueError(f"Not paired on {field} {key}")
        if blind["status"]!="ok" or de["status"]!="ok":
            activation=None
            hunts=[]
            streams=[]
            equals=None
        else:
            for a in (blind,de):
                for f in ("log","pose"):
                    if digest(args.raw / a[f])!=a[f+"_sha256"]:
                        raise ValueError(f"Changed {f} {key}")
            log=(args.raw/blind["log"]).read_text()
            streams=[list(map(int,s.split())) for s in re.findall(r"Population renewals: steps([^\r\n]*)",log)]
            expected=int(blind["options"][blind["options"].index("--exhaustiveness")+1]) if "--exhaustiveness" in blind["options"] else 8
            # --verbosity=1 native mode can place progress markers on the same line as the first event.
            if len(streams)!=expected or any(ss!=[256*i for i in range(1,len(ss)+1)] for ss in streams):
                raise ValueError(f"Missing or invalid per-trajectory event telemetry {key}: {streams}")
            hunts=[int(x) for x in re.findall(r"Search trajectory: [^\n]*?hunt_calls=(\d+)",log)]
            if len(hunts)!=expected or sorted((n-1)//256 for n in hunts)!=sorted(map(len,streams)):
                raise ValueError(f"Completed hunt counts do not reproduce the scheduled events {key}")
            activation=any(streams)
            equals=blind["pose_sha256"]==de["pose_sha256"]
            if not activation and not equals:
                raise ValueError(f"Different results without a scheduled restart {key}")
        row=dict(task_id=key[0],regime=key[1],seed=key[2],target=tasks[key[0]]["target"],task_type=tasks[key[0]]["task_type"],
                 blind_status=blind["status"],de_status=de["status"],trajectories=len(streams),trajectories_with_restart=sum(bool(ss) for ss in streams),
                 min_hunts=min(hunts,default=None),max_hunts=max(hunts,default=None),total_restarts=sum(len(ss) for ss in streams),any_restart=activation,identical_published_pool=equals)
        if activation is not None:
            task=tasks[key[0]]
            ref=args.data/task["reference"]
            if digest(ref)!=blind["reference_sha256"]:
                raise ValueError(f"Changed geometry reference {key}")
            serials,coords=references(ref)
            pools=[]
            for rec in (de,blind):
                values=[float(mapped_rmsd(xyz,coords)) for _,_,xyz in models(args.raw/rec["pose"],serials)]
                pools.append((values[0],min(values)))
            delta_first=pools[1][0]-pools[0][0]
            delta_best=pools[1][1]-pools[0][1]
            row.update(de_top1_A=pools[0][0],blind_top1_A=pools[1][0],de_oracle_A=pools[0][1],blind_oracle_A=pools[1][1],
                       blind_minus_de_top1_A=delta_first,blind_minus_de_oracle_A=delta_best,
                       blind_minus_de_regret_A=delta_first-delta_best)
        rows.append(row)
    args.out.mkdir(parents=True,exist_ok=True)
    if not rows:
        raise ValueError("No complete pairs")
    with (args.out/"pairs.csv").open("w") as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)),lineterminator="\n")
        w.writeheader();w.writerows(rows)
    report=[]
    for regime,seed in sorted({(r["regime"],r["seed"]) for r in rows}):
        for kind in ["all", *sorted({r["task_type"] for r in rows})]:
            rs=[r for r in rows if r["regime"]==regime and r["seed"]==seed and (kind=="all" or r["task_type"]==kind)]
            if rs:
                report.append(dict(regime=regime,seed=seed,task_type=kind,complete_pairs=len(rs),with_valid_pools=sum(r["any_restart"] is not None for r in rs),
                                   any_restart=sum(r["any_restart"] is True for r in rs),
                                   identical_when_inactive=sum(r["any_restart"] is False and r["identical_published_pool"] is True for r in rs),
                                   identical_when_active=sum(r["any_restart"] is True and r["identical_published_pool"] is True for r in rs),
                                   streams=sum(r["trajectories"] for r in rs),active_streams=sum(r["trajectories_with_restart"] for r in rs)))
    for item in report:
        rs=[r for r in rows if r["regime"]==item["regime"] and r["seed"]==item["seed"] and (item["task_type"]=="all" or r["task_type"]==item["task_type"]) and r["any_restart"] is True]
        item["active_blind_better_top1"]=sum(r["blind_minus_de_top1_A"] < -1e-6 for r in rs)
        item["active_blind_worse_top1"]=sum(r["blind_minus_de_top1_A"] > 1e-6 for r in rs)
        for metric in ("top1","oracle","regret"):
            vals=[r["blind_minus_de_"+metric+"_A"] for r in rs]
            item["active_mean_blind_minus_de_"+metric+"_A"]=statistics.mean(vals) if vals else None
    (args.out/"summary.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps([r for r in report if r["task_type"]=="all"]))


if __name__=="__main__":
    main()
