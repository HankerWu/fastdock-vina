"""Report aligned common-K pose metrics and assay pairs with disjoint experimental intervals."""
import argparse
import csv
from collections import defaultdict
from pathlib import Path
from statistics import mean,median

HERE=Path(__file__).resolve().parent

def read(path):
    with path.open() as f: return list(csv.DictReader(f))

def write(path,rows):
    with path.open("w") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

def structure(tables):
    cells=read(tables/"cells.csv")
    ranks=defaultdict(list)
    for r in read(tables/"ranks.csv"):
        ranks[r["task_id"],r["engine"]].append((int(r["rank"]),float(r["rmsd_A"])))
    bytask=defaultdict(list)
    for r in cells: bytask[r["task_id"]].append(int(r["modes"]))
    k={task:min(vals) for task,vals in bytask.items()}
    rows=[]
    for arm in ("dry","water"):
        for engine in sorted({c["engine"] for c in cells}):
            group=[c for c in cells if c["engine"]==engine and c["task_id"].endswith("_"+arm)]
            good=[c for c in group if c["status"]=="ok"]
            common=[]
            for c in good:
                task=c["task_id"]
                if k[task]:
                    common.append(min(err for rank,err in ranks[task,engine] if rank<=k[task]))
            rows.append({"arm":arm,"engine":engine,"attempts":len(group),"ok":len(good),
                         **{key:mean(float(c[key]) for c in good) for key in ["top1_A","best3_A","best5_A","oracle_A"]},
                         "commonK_oracle_A":mean(common) if common else "",
                         "top1_median_A":median(float(c["top1_A"]) for c in good),
                         "top1_over_5A":sum(int(c["severe_top1"]) for c in good),
                         "hard_clash":sum(int(c["hard_clash_top1"]) for c in good),
                         "total_cpu_s":sum(float(c["cpu_s"]) for c in group)})
    write(tables/"engine_arm.csv",rows)
    write(tables/"common_k.csv",[{"task":t,"available_K":n} for t,n in sorted(k.items())])

def assay(tables):
    intervals={r["molecule"]:r for r in read(HERE/"assay/paper_intervals.csv")}
    rows=[]
    pairs=read(tables/"pairs.csv")
    scores=read(tables/"scores.csv")
    for engine in sorted({r["engine"] for r in pairs}):
        s={(r["compound"],r["seed"]):float(r["score"]) for r in scores if r["engine"]==engine}
        keep=[r for r in pairs if r["engine"]==engine and float(r["fold"])>=3]
        verified=[r for r in keep if float(intervals[r["stronger"]]["upper95_nM"])<
                  float(intervals[r["weaker"]]["lower95_nM"])]
        row={"engine":engine,"threefold_n":len(keep),"threefold_credit":sum(float(r["credit"]) for r in keep),
             "threefold_disjoint95_n":len(verified),"disjoint95_credit":sum(float(r["credit"]) for r in verified)}
        for seed in sorted({z for mol,z in s}):
            d=[s[r["weaker"],seed]-s[r["stronger"],seed] for r in keep]
            row["credit_seed_"+seed]=sum(1 if delta>0 else .5 if delta==0 else 0 for delta in d)
        rows.append(row)
    write(tables/"intervals.csv",rows)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("type",choices=["structure","assay"])
    p.add_argument("tables",type=Path)
    args=p.parse_args()
    {"structure":structure,"assay":assay}[args.type](args.tables)
