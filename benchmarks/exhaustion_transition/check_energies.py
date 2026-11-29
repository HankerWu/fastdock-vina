"""Recover every exhausted direction's ten measured Armijo tests and first eligible length."""
import argparse
import json
import tarfile
from collections import defaultdict
import numpy as np
from run_panel_traces import HERE,panel
from evaluate import read

def audit(out,write=False):
    observed={(r['experiment'],r['cell']):r for r in read(out/'cells.csv')}
    via={(r['experiment'],'-'.join(r[k] for k in ('query','receiver','seed'))):r for r in read(HERE/'results/cells.csv')}
    stages={(r['arm'],r['cell']):r for r in read(HERE/'results/stages.csv')}
    results=[];totals=defaultdict(list)
    for (arm,cell),r in sorted(observed.items()):
        for f in ['pool_sha256','hunt_evals','second_evals','explicit_evals','modes','status']:
            assert r[f]==via[arm,cell][f]
    for arm in sorted({a for a,_ in observed}):
        with tarfile.open(out/(arm+'.tar.xz')) as t:
            for cell in sorted(cell for a,cell in observed if a==arm):
                by=defaultdict(list)
                for l in t.extractfile(cell+'/exhaustions').read().decode().splitlines():
                    worker,step,picked,*floats=l.split()
                    base,temp,pg,*trials=map(float,floats)
                    assert pg<0 and temp>0 and len(trials)==20
                    alphas=np.array(trials[0::2]);energies=np.array(trials[1::2])
                    assert np.all(alphas>0) and np.all(alphas[:-1]>=alphas[1:])
                    assert not np.any(energies-base<.0001*alphas*pg)
                    eligible=np.nonzero(np.isfinite(energies)&(energies<=base+temp))[0]
                    which=int(eligible[0]+1) if len(eligible) else 0
                    assert which==int(picked)
                    by[int(worker)].append((int(step),which))
                for worker in range(1,4):
                    pairs=by[worker];eligible=[a for a in pairs if a[1]]
                    row=dict(arm=arm,cell=cell,worker=worker,exhaustions=len(pairs),eligible=len(eligible),
                             first=pairs[0][0] if pairs else None,first_eligible=eligible[0][0] if eligible else None,
                             first_was_eligible=int(bool(pairs and pairs[0][1])))
                    results.append(row);totals[arm].append(row)
                if arm.startswith('transition'):
                    assert sum(int(bool(picked)) for v in by.values() for _,picked in v)==int(stages[arm,cell]['queued'])
    entries=[]
    for arm,rows in totals.items():
        entries.append(dict(arm=arm,workers=len(rows),workers_exhausting=sum(r['exhaustions']>0 for r in rows),
            directions=sum(r['exhaustions'] for r in rows),eligible=sum(r['eligible'] for r in rows),
            first_exhausted_eligible=sum(r['first_was_eligible'] for r in rows),workers_with_eligible=sum(r['eligible']>0 for r in rows)))
    if write:
        panel.csvfile(out/'workers.csv',results);panel.csvfile(out/'counts.csv',entries)
    else:
        for name,rs in [('workers.csv',results),('counts.csv',entries)]:
            assert read(out/name)==[{k:'' if v is None else str(v) for k,v in r.items()} for r in rs]
    print(json.dumps(entries))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--write',action='store_true')
    audit(HERE/'energy_trials',**vars(p.parse_args()))
