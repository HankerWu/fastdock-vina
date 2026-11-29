"""Measure all ten rejected energies on both common-input and native paths."""
import argparse
import gzip
import json
import os
import subprocess
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from build_observer import HERE
from run_panel_traces import panel,label

def build(src,native,observer,dest):
    dest.mkdir(parents=True)
    hdr=(src/'src/lib/bfgs.h').read_text()
    hdr=hdr.replace('#include <functional>', '''#include <functional>
#include <fstream>
#include <iomanip>
#include <cstdlib>
namespace rejection {extern thread_local int step, worker;}''')
    anchor='fl alpha = 1;'
    assert hdr.count(anchor)==1
    hdr=hdr.replace(anchor,anchor+'\n    fl energies[10], alphas[10];')
    anchor='if (probe && probe->trial < 0'
    hdr=hdr.replace(anchor,'if (probe) { energies[trial]=f1; alphas[trial]=alpha; }\n        '+anchor)
    anchor='probe->available = probe->trial >= 0;'
    assert hdr.count(anchor)==1
    hdr=hdr.replace(anchor,'''{
            probe->available = probe->trial >= 0;
            static std::ofstream log(std::getenv("FD_EXHAUSTIONS"));
            VINA_CHECK(log.good());
            log << std::setprecision(17) << rejection::worker << ' ' << rejection::step << ' '
                << probe->trial+1 << ' ' << f0 << ' ' << probe->window << ' ' << pg;
            for (unsigned i=0;i<10;++i) log << ' ' << alphas[i] << ' ' << energies[i];
            log << '\\n';
        }''')
    (dest/'bfgs_audit.h').write_text(hdr)
    (dest/'quasi_audit.h').write_text((src/'src/lib/quasi_newton.h').read_text().replace('"bfgs.h"','"bfgs_audit.h"'))
    (dest/'quasi_newton.cpp').write_text((src/'src/lib/quasi_newton.cpp').read_text().replace('"quasi_newton.h"','"quasi_audit.h"'))
    mc=(observer/'monte_carlo.cpp').read_text()
    anchor='transition_audit::tape tape(generator);'
    mc=mc.replace(anchor,'++rejection::worker;\n        '+anchor)
    anchor='const bool transferred = probe.available;'
    mc=mc.replace(anchor,'''rejection::step=static_cast<int>(step);
        if (std::getenv("FD_DISABLE_QUEUE")) probe.available=false;
        '''+anchor)
    anchor='#include "observer.h"'
    (dest/'monte_carlo.cpp').write_text(mc.replace(anchor,anchor+'\nnamespace rejection {thread_local int step=0, worker=0;}'))
    flags,link=json.loads((observer/'build.json').read_text())['commands']
    flags=flags[:flags.index('-c')]
    cmds=[]
    for name in ('quasi_newton','monte_carlo'):
        o=dest/(name+'.o')
        cmds.append(flags+['-c',str(dest/(name+'.cpp')),'-o',str(o)])
        idx=next(i for i,arg in enumerate(link) if arg.endswith('/'+name+'.o'))
        link[idx]=str(o)
    link[-1]=str(dest/'vina')
    cmds.append(link)
    for cmd in cmds:subprocess.run(cmd,check=True)
    (dest/'build.json').write_text(json.dumps(dict(commands=cmds,elf=panel.digest(dest/'vina'),
                       instrumented_quasi=panel.digest(dest/'quasi_newton.cpp'),header=panel.digest(dest/'bfgs_audit.h'),
                       mc=panel.digest(dest/'monte_carlo.cpp')),indent=2)+'\n')

def one(job):
    binary,work,base,spec,role,mode=job
    _,_,q,r,_,seed,_=spec
    cell=f"{q['pdb']}-{r['pdb']}-{seed}"
    arm=label(role,role if mode=='native' else 'parent',mode,False)
    dest=work/arm/cell;dest.mkdir(parents=True)
    donor=base/'parent-parent-native'/cell if mode=='absolute' else dest
    os.environ.update(FD_EXHAUSTIONS=str(dest/'exhaustions'),FD_TRANSITION_TAPE=str(donor/'tape'),
            FD_TRANSITION_MODE='schedule' if mode=='absolute' else 'record',FD_HANDOFF_TRACE=str(dest/'trace'))
    if role=='prior':os.environ['FD_DISABLE_QUEUE']='1'
    else:os.environ.pop('FD_DISABLE_QUEUE',None)
    if mode=='absolute':os.environ['FD_UPSTREAM_POINTS']=str(donor/'proposals')
    else:os.environ.pop('FD_UPSTREAM_POINTS',None)
    row,_=panel.dock(('candidate',binary,dest,spec))
    assert row['status']=='ok' and row['pool_sha256']==panel.digest(next((base/arm/cell).glob('*.pdbqt')))
    return dict(row,experiment=arm,cell=cell)

def run(binary,work,base,out,jobs):
    work.mkdir(parents=True)
    specs=[s for s in panel.panel(work/'fixtures') if s[0]=='reciprocal']
    with ProcessPoolExecutor(jobs) as pool:rows=list(pool.map(one,[(binary,work,base,s,r,m) for r in ('prior','transition') for m in ('native','absolute') for s in specs]))
    out.mkdir(parents=True)
    panel.csvfile(out/'cells.csv',rows)
    (out/'build.json').write_bytes((binary.parent/'build.json').read_bytes())
    import tarfile
    for role in ('prior','transition'):
        for mode in ('native','absolute'):
            arm=label(role,role if mode=='native' else 'parent',mode,False)
            with tarfile.open(out/(arm+'.tar.xz'),'w:xz',preset=4) as tar:
                for f in (work/arm).glob('*/*'):
                    if f.name=='exhaustions' or f.suffix=='.log':tar.add(f,arcname=f.relative_to(work/arm))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    subs=p.add_subparsers(dest='op',required=True)
    for fn,names in [(build,['src','native','observer','dest']),(run,['binary','work','base','out'])]:
        sub=subs.add_parser(fn.__name__)
        for name in names:sub.add_argument(name,type=lambda x:Path(x).resolve())
        if fn==run:sub.add_argument('--jobs',type=int,default=2)
    args=vars(p.parse_args());{'build':build,'run':run}[args.pop('op')](**args)
