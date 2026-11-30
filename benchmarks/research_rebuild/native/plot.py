"""Draw target-equal receptor-frame RMSD distributions for the frozen primary panel."""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from run import D100

directory=Path(sys.argv[1])
historical=pd.read_csv(D100/"structural/results/cells.csv.gz")
fresh=pd.read_csv(directory/"cells.csv.gz")
data=pd.concat([historical[historical.engine.isin(["official","stable"])],
                fresh[fresh.engine.isin(["halton","iid"])]])
data=data[(data.regime=="nominal")&(data.seed==410017)&(data.target!="FOLR1")]
fig,axes=plt.subplots(1,2,figsize=(9,4),sharey=True,layout="constrained")
styles=[("official","Official / parent","#17354a"),("stable","Production Pro","#3f8d7e"),
        ("iid","IID multistart","#ca8a28"),("halton","Halton multistart","#a63950")]
for ax,field,title in zip(axes,["top1_A","oracle_A"],["First-ranked pose","Best pose in returned pool"]):
    for engine,label,color in styles:
        rows=data[data.engine==engine].sort_values(field)
        weight=1/rows.groupby("target").target.transform("size")/rows.target.nunique()
        ax.step(np.r_[0,rows[field]],np.r_[0,weight.cumsum()],where="post",label=label,color=color,lw=1.8)
    ax.set(xlabel="Symmetry-corrected heavy-atom RMSD (Å)",title=title,xlim=(0,23),ylim=(0,1.015))
    ax.grid(axis="y",alpha=.22);ax.spines[["right","top"]].set_visible(False)
axes[0].set_ylabel("Cumulative fraction, equal weight per target")
axes[1].legend(loc="lower right",frameon=False)
fig.savefig(directory/"distributions.png",dpi=160)
