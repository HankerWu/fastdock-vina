"""Plot same-task budget interactions with the paired target-cluster intervals."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd


def render(table, figure):
    df = pd.read_csv(table)
    df = df[(df.seed==410017)&df.support.eq("both_profiles")].set_index(["engine","baseline","metric"])
    pairs = [("stable","official","Production vs official"),("bfgs","bfgs_pre","BFGS repair vs its parent"),
             ("de","official","Original DE vs official"),("blind","de","Timed restart vs DE")]
    endpoints = [("top1_A","Top-1","#235b81"),("oracle_A","Oracle","#af4a25")]
    fig, (left, right) = plt.subplots(1, 2, figsize=(9.7,4.5), gridspec_kw={"width_ratios":[1,1]}, sharey=True)
    fig.subplots_adjust(left=.286,right=.97,top=.81,bottom=.2,wspace=.19)
    for ax in (left,right):
        ax.axvline(0,color="#81858b",lw=.9,ls="--")
        ax.spines[["left","right","top"]].set_visible(False)
        ax.tick_params(axis='y',length=0)
        ax.grid(axis='x',color='#e3e5e7',lw=.6)
        ax.set_axisbelow(True)
    labels=[]
    for idx,(arm,base,label) in enumerate(pairs):
        t=df.loc[(arm,base,"top1_A")]
        labels.append(f"{label}\n{int(t.tasks)} tasks, {int(t.targets)} targets")
        for k,(metric,_,color) in enumerate(endpoints):
            r=df.loc[(arm,base,metric)]
            y=idx+(-.13 if k==0 else .13)
            left.plot([r.nominal_delta,r.native_delta],[y,y],color=color,lw=1.4)
            left.plot(r.nominal_delta,y,marker='o',mec=color,mfc='white',ms=6,mew=1.4)
            left.plot(r.native_delta,y,marker='o',mec=color,mfc=color,ms=6)
            right.errorbar(r.change,y,xerr=[[r.change-r.change_lo95],[r.change_hi95-r.change]],
                           fmt='o',color=color,ms=5,capsize=3,lw=1.4)
    left.set_yticks(range(len(labels)),labels,fontsize=9)
    left.set_ylim(len(labels)-.55,-.55)
    left.set_title("Error contrast at each budget",loc='left',size=11,weight='bold')
    right.set_title("Change in contrast, 95% interval",loc='left',size=11,weight='bold')
    left.set_xlabel("Candidate minus comparator (Å)")
    right.set_xlabel("Native minus nominal contrast (Å)")
    fig.suptitle("Budget dependence of native search on identical tasks", x=.035,ha="left",y=.975,
                 fontsize=14,weight="bold")
    handles=[Line2D([],[],marker='o',mfc='white',mec='#333',color='none',label='Nominal'),
             Line2D([],[],marker='o',color='#333',ls='none',label='Native default')]
    handles.extend(Line2D([],[],color=c,lw=2,label=n) for _,n,c in endpoints)
    fig.legend(handles=handles,loc='lower center',ncol=4,frameon=False,bbox_to_anchor=(.53,-.002))
    fig.savefig(figure,dpi=160,metadata={"Software":"Matplotlib"})
    plt.close(fig)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("table",type=Path); p.add_argument("figure",type=Path)
    a=p.parse_args(); render(a.table,a.figure)
