"""Empirical receptor-frame Top-1 distributions from the registered experiments."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from analyze import grouped_rows, HERE


def main():
    rows=grouped_rows()
    fig,axes=plt.subplots(2,2,figsize=(10,7),sharex=True,sharey=True)
    panels=[("fixed","reciprocal",None,"Five targets · two disclosed seeds"),
            ("eight_streams","reciprocal",None,"Five targets · eight disclosed seeds"),
            ("prospective","reciprocal","ADRB2","ADRB2 · reciprocal · four seeds"),
            ("prospective","cognate","XIAP","XIAP · cognate · four seeds")]
    labels={"official":"Official / FastDock parent","stable":"Deployed Pro","preimage":"Previous candidate","candidate":"Exhaustion transfer"}
    colors=["#24334a","#9c4a29","#747484","#00816b"]
    for ax,(p,c,t,title) in zip(axes.flat,panels):
        filtered=[r for r in rows if r["panel"]==p and r["cohort"]==c and r["status"]=="ok" and (t is None or r["target"]==t)]
        vals=lambda a: sorted(float(r["first"]) for r in filtered if r['arm']==a)
        assert vals("official")==vals("parent")
        for (a,label),color in zip(labels.items(),colors):
            v=vals(a)
            if v:
                ax.step([0,*v,18],[0,*(np.arange(1,len(v)+1)/len(v)),1],
                        where="post",color=color,label=label,lw=1.8,linestyle="--" if a=='preimage' else "-")
        ax.set_title(title,loc="left",fontsize=11)
        ax.grid(axis="y",alpha=0.2)
        ax.set(xlim=(0,18),ylim=(0,1.02))
        ax.spines[["top","right"]].set_visible(False)
    for ax in axes[1]:
        ax.set_xlabel("Top-1 heavy-atom RMSD (Å)")
    for ax in axes[:,0]:
        ax.set_ylabel("Cumulative fraction")
    handles,names=axes[0,0].get_legend_handles_labels()
    fig.legend(handles,names,loc="lower center",ncol=4,frameon=False)
    fig.tight_layout(rect=(0,0.06,1,1))
    fig.savefig(HERE/"top1_ecdf.png",dpi=150,bbox_inches="tight")
    plt.close(fig)


if __name__=="__main__":
    main()
