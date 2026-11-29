"""Run native and fixed-random-stream reciprocal trajectories from verified structure inputs."""
import argparse
import gzip
import json
import os
import shutil
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'geometry_comparison/upstream/four_versions'))
import run_panel as panel

# phase positions and lengths come from the donor on each worker.
NATIVE=[(x,x,'native',False) for x in ('parent','prior','transition')]
NATIVE.extend((x,x,'native',True) for x in ('prior','transition'))
MATCHED=[(x,d,'schedule',False) for d in ('parent','prior','transition') for x in ('prior','transition')]
MATCHED += [('parent','parent','schedule',False),('prior','parent','absolute',False),('transition','parent','absolute',False)]

def label(role,donor,mode,quenched):
    return role+'-'+donor+'-'+mode+('-quenched' if quenched else '')

def run_cell(job):
    configuration,spec,bins,work=job
    role,donor,mode,quenched=configuration
    arm=label(*configuration)
    _,_,q,r,_,seed,_=spec
    cell=f"{q['pdb']}-{r['pdb']}-{seed}"
    dest=work/arm/cell
    dest.mkdir(parents=True)
    donor_dest=dest if mode=='native' else work/label(donor,donor,'native',False)/cell
    os.environ.update(FD_TRANSITION_TAPE=str(donor_dest/'tape'),FD_TRANSITION_MODE='record' if mode=='native' else 'schedule',
                      FD_HANDOFF_TRACE=str(dest/'trace'))
    os.environ.pop('FD_UPSTREAM_POINTS',None)
    if mode=='absolute':os.environ['FD_UPSTREAM_POINTS']=str(donor_dest/'proposals')
    run=panel.execute
    def launch(cmd,log,t):
        if quenched:cmd.append('--separate_hunt_chain')
        (dest/'argv.json').write_text(json.dumps(cmd)+'\n')
        return run(cmd,log,t)
    panel.execute=launch
    binary=bins/('observe-'+role)/'vina'
    try:
        row,ranks=panel.dock(('parent' if role=='parent' else 'candidate',binary,dest,spec))
    finally:
        panel.execute=run
    assert row['status']=='ok',str(dest)
    for i in (1,2,3):
        t=dest/f'trace.{i}'
        if role=='parent' and mode=='native':
            with t.open() as f, (dest/f'proposals.{i}').open('w') as out:
                for line in f:
                    if line.startswith('P\t'):
                        out.write(line.split('\t')[4]+'\n')
        compressed=dest/f'trace.{i}.gz'
        with t.open('rb') as f, gzip.open(compressed,'wb',compresslevel=2) as g:shutil.copyfileobj(f,g)
        t.unlink()
    return dict(row,experiment=arm,donor=donor,role=role,mode=mode,quenched=int(quenched)), [dict(r,experiment=arm) for r in ranks]

def run(work,out,bins,jobs):
    work.mkdir(parents=True)
    specs=[s for s in panel.panel(work/'fixtures') if s[0]=='reciprocal']
    assert len(specs)==20
    cells,ranks=[],[]
    for configurations in (NATIVE,MATCHED):
        with ProcessPoolExecutor(jobs) as pool:
            for a,b in pool.map(run_cell,[(c,s,bins,work) for c in configurations for s in specs]):
                cells.append(a);ranks.extend(b)
        panel.csvfile(work/'cells.csv',cells)
        panel.csvfile(work/'ranks.csv',ranks)
    out.mkdir(parents=True)
    for f in ('cells.csv','ranks.csv'):shutil.copyfile(work/f,out/f)
    from pack import pack
    pack(work,out/'traces',jobs)
    for engine in ('parent','prior','transition'):
        shutil.copyfile(bins/('observe-'+engine)/'build.json',out/(engine+'-build.json'))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ('work','out','bins'):p.add_argument(arg,type=lambda x:Path(x).resolve())
    p.add_argument('--jobs',type=int,default=2)
    run(**vars(p.parse_args()))
