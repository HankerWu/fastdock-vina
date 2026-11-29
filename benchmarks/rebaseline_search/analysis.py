"""Verify newly published coordinates and reconstruct the paired four-source tables."""
import argparse
import itertools
import json
import statistics
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from fixed import HERE, UP, panel
from evaluate import read, summaries, verify


def key(row):
    return tuple(row[k] for k in ("cohort","target","query","receiver","seed"))


def comparison(out):
    out.mkdir(exist_ok=True,parents=True)
    # These stable rows were freshly rerun and checked against the deployed source at 1c672a8.
    upstream=[r for r in read(HERE.parent/"fork_structure/fixed/cells.csv") if r["arm"] in ("official","parent")]
    native=read(HERE.parent/"gate_cost/fixed/cells.csv")
    pre=read(HERE/"preimage/cells.csv")
    control=read(HERE/"quenched/cells.csv")
    results={}
    for name,group in [("preimage",pre),("quenched",control),("stable",native)]:
        results[name]={key(r):r for r in group}
    assert len(native)==len(pre)==65 and len(upstream)==130 and len(control)==40
    assert all(r["arm"]=="stable" for r in native)
    assert set(results["preimage"])==set(results["stable"])
    assert set(results["quenched"])=={k for k in results["preimage"] if k[0] in ("reciprocal","cognate")}
    audits={n:verify(HERE/n,len(x)) for n,x in [("preimage",pre),("quenched",control)]}
    panel.csvfile(out/"cells.csv",native+upstream+pre)
    summaries(out)
    # Factor comparison: b vs a estimates isolating the hunt chain + proposal geometry.
    # c vs b changes just the mutated coordinates and all of their downstream consequences.
    contrasts=[]
    for ka,kb in (("stable","quenched"),("quenched","preimage")):
        for spec in sorted(set(results[ka]) & set(results[kb])):
            if spec[0] not in ("reciprocal","cognate"):
                continue
            a,b=[results[k][spec] for k in (ka,kb)]
            assert a["status"]==b["status"]=="ok"
            deltas={"delta_"+m:float(b[m])-float(a[m]) for m in
                    ("first","best5","best","regret","hunt_evals","second_evals","explicit_evals")}
            assert abs(deltas["delta_first"]-deltas["delta_best"]-deltas["delta_regret"])<1e-10
            contrasts.append(dict(zip(("cohort","target","query","receiver","seed"),spec),previous=ka,current=kb,**deltas))
    panel.csvfile(out/"factor_pairs.csv",contrasts)
    factor=[]
    for (cohort,a,b),rows in itertools.groupby(sorted(contrasts,key=lambda r:(r["cohort"],r["previous"],r["current"])),
                                         lambda r:(r["cohort"],r["previous"],r["current"])):
        group=list(rows)
        for target in ["ALL"]+sorted({r["target"] for r in group}):
            part=[r for r in group if target=="ALL" or r["target"]==target]
            values={f:statistics.mean(r[f] for r in part) for f in deltas}
            factor.append(dict(cohort=cohort,previous=a,current=b,target=target,n=len(part),**values))
    panel.csvfile(out/"factor.csv",factor)
    # Correlated seeds/directions within each protein stay together. Full support: 5**5 ordered samples.
    block=[]
    for baseline in ("official","parent","stable"):
        rows=[r for r in read(out/"paired.csv") if r["cohort"]=="reciprocal" and r["baseline"]==baseline]
        assert len(rows)==20 and all(r["delta_first"] for r in rows)
        targets=sorted({r["target"] for r in rows})
        assert len(targets)==5
        means=[statistics.mean(float(r["delta_first"]) for r in rows if r["target"]==t) for t in targets]
        dist=[statistics.mean(z) for z in itertools.product(means,repeat=len(targets))]
        lo,hi=np.quantile(dist,[.025,.975])
        leave=[statistics.mean(means[:i]+means[i+1:]) for i in range(len(means))]
        block.append(dict(baseline=baseline,unit="target",blocks=len(means),resamples=len(dist),
                          mean_delta=statistics.mean(means),empirical_bootstrap_lo=lo,empirical_bootstrap_hi=hi,
                          min_leave_one_out=min(leave),max_leave_one_out=max(leave)))
    panel.csvfile(out/"target_uncertainty.csv",block)
    (out/"verification.json").write_text(json.dumps(audits,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write",action="store_true")
    args=p.parse_args()
    if args.write:
        comparison(HERE/"comparison")
    else:
        with TemporaryDirectory() as td:
            tmp=Path(td)
            comparison(tmp)
            assert {f.name for f in tmp.iterdir()}=={f.name for f in (HERE/"comparison").iterdir()}
            for path in tmp.iterdir():
                assert path.read_bytes()==(HERE/"comparison"/path.name).read_bytes(),path.name
