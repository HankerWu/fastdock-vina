"""Post hoc, symmetric cost diagnostics for all six engine pairs in the trajectory comparison."""
import argparse
import csv
import itertools
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent
ENGINES=("official","parent","stable","de")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("work",type=Path,nargs="?",default=HERE/"trajectory")
    args=p.parse_args()
    measured=json.loads((args.work/"confirmation.json").read_text())
    with (args.work/"cells.csv").open() as stream:
        cells={(r["task_id"],r["seed"],r["role"]):r for r in csv.DictReader(stream)}
    rows=[]
    for task,seeds in measured.items():
        for seed,engines in seeds.items():
            for a,b in itertools.combinations(ENGINES,2):
                ma,mb=engines[a],engines[b]
                row=dict(task_id=task,seed=seed,reference=a,comparator=b)
                if "median" in ma and "median" in mb:
                    ratio=mb["median"]/ma["median"]
                    eligible=all(v["identical"] and v["spread"]<=1.25 for v in (ma,mb)) and .8<=ratio<=1.25
                    x=cells[task,seed,a];y=cells[task,seed,b]
                    row.update(eligible=int(eligible),ratio=ratio,reference_spread=ma["spread"],comparator_spread=mb["spread"],
                               delta_top1_A=float(y["top1_A"])-float(x["top1_A"]),
                               delta_oracle_A=float(y["oracle_A"])-float(x["oracle_A"]))
                else:
                    row["eligible"]=0
                rows.append(row)
    with (args.work/"secondary_direct_pairs.csv").open("w") as stream:
        w=csv.DictWriter(stream,fieldnames=list(dict.fromkeys(k for r in rows for k in r)),lineterminator="\n")
        w.writeheader(); w.writerows(rows)


if __name__=="__main__":
    main()
