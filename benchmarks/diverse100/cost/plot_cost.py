"""Plot both prospectively registered confirmation gates for all new cost cells."""
import argparse
from pathlib import Path
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

HERE=Path(__file__).resolve().parent
ARMS={"official":("#172b4d","o"),"parent":("#0072b2","s"),"stable":("#d55e00","D"),"de":("#009e73","^")}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("work",nargs="?",type=Path,default=HERE/"trajectory")
    args=p.parse_args()
    with (args.work/"cells.csv").open() as f:
        rows=list(csv.DictReader(f))
    strata=list(dict.fromkeys((r["task_id"],r["seed"]) for r in rows))
    loc={k:i for i,k in enumerate(strata)}
    offset=dict(zip(ARMS,[-.18,-.06,.06,.18]))
    fig,(left,right)=plt.subplots(1,2,figsize=(9,4.8),sharey=True,
                                 gridspec_kw={"width_ratios":[1.25,1]})
    fig.subplots_adjust(left=.21,right=.98,top=.76,bottom=.17,wspace=.15)
    fig.text(.03,.94,"Matched-cost confirmation across three sites",fontsize=16,weight="bold",ha="left")
    fig.text(.03,.865,"Two unseen seeds per site  ·  Three native executions per timing estimate",fontsize=10,ha="left")
    for ax in (left,right):
        ax.set_axisbelow(True)
        ax.grid(axis="x",color="#dddddd",lw=.6)
        ax.spines[["top","right","left"]].set_visible(False)
        ax.tick_params(axis="both",length=0,pad=5)
        ax.set_ylim(len(strata)-.55,-.55)
        for i in range(len(strata)-1):
            if strata[i][0]!=strata[i+1][0]:
                ax.axhline(i+.5,color="#b8bcc1",lw=.6)
    left.axvspan(.8,1.25,color="#e2f2e6",zorder=0)
    left.axvline(1,color="#849b92",lw=.8)
    left.set_xlim(.72,1.50);left.set_xticks([.8,1,1.25,1.5])
    left.set_xlabel("Median CPU / official CPU")
    right.axvspan(1,1.25,color="#e2f2e6",zorder=0)
    right.axvline(1.25,color="#849b92",lw=.8)
    right.set_xlim(.96,1.5);right.set_xticks([1,1.1,1.25,1.4,1.5])
    right.set_xlabel("Slowest / fastest repeat")
    labels=[f"{t.split('_')[0]} {t.split('_')[1]}  ·  {s}" for t,s in strata]
    left.set_yticks(np.arange(len(strata)),labels)
    bands=[Line2D([],[],color=c,marker=m,linestyle="None",label=r) for r,(c,m) in ARMS.items()]
    for r in rows:
        arm=r["role"]
        if not r.get("vs_official"):continue
        y=loc[(r["task_id"],r["seed"])]+offset[arm]
        color,marker=ARMS[arm]
        left.plot(float(r["vs_official"]),y,color=color,marker=marker,ms=5,ls="None")
        right.plot(float(r["repeat_max_min"]),y,color=color,marker=marker,ms=5,ls="None")
    fig.legend(handles=bands,ncol=4,frameon=False,loc="upper center",bbox_to_anchor=(.59,.855),handlelength=1,columnspacing=1.8)
    fig.savefig(args.work/"clock_confirmation.png",dpi=150,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    main()
