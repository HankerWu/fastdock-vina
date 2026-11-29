"""Verify transfer ON on both walk origins with an untouched candidate executable."""
import argparse
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from run_panel_traces import HERE,panel
sys.path.insert(0,str(HERE.parent/'rebaseline_search'))
from fixed import execute_cell

def run(binary,work,out,jobs):
    work.mkdir(parents=True)
    specs=[s for s in panel.panel(work/'fixtures') if s[0]=='reciprocal']
    opts=('preimage','quenched')
    for role in opts:(work/role).mkdir()
    with ProcessPoolExecutor(jobs) as p:
        result=list(p.map(execute_cell,[(role,binary,work/role,s) for role in opts for s in specs]))
    rows=[dict(k,origin=role) for role,group in zip(opts,(result[:20],result[20:])) for k,_ in group]
    out.mkdir(parents=True)
    panel.csvfile(out/'untouched.csv',rows)
    import tarfile
    with tarfile.open(out/'untouched-raw.tar.xz','w:xz') as t:
        for role in opts:
            for f in sorted((work/role).iterdir()):t.add(f,arcname=f.relative_to(work))
    (out/'untouched.sha256').write_text(panel.digest(binary)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ('binary','work','out'):p.add_argument(arg,type=lambda x:Path(x).resolve())
    p.add_argument('--jobs',type=int,default=2)
    run(**vars(p.parse_args()))
