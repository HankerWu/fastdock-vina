"""Pool lossless Cartesian readouts and binary64 conformation states by input, across all arms."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import lzma
import zipfile
import tarfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree

def pack_cell(args):
    runs,out,cell=args
    index={}
    states=[]
    coord=[]
    hashed=[]
    events=[]
    energies=[]
    arms=sorted(p.parent.name for p in runs.glob('*/'+cell))
    with tarfile.open(out/(cell+'.cli.tar.xz'),'w:xz',preset=3) as tar:
        for arm_no,arm in enumerate(arms):
            base=runs/arm/cell
            for p in sorted(base.iterdir()):
                if p.name.startswith(('proposals.','trace.')):continue
                tar.add(p,arcname=f'{arm}/{p.name}')
            for worker in range(1,4):
                data=gzip.decompress((base/f'trace.{worker}.gz').read_bytes())
                hashed.append([arm,worker,len(data),hashlib.sha256(data).hexdigest()])
                for l in data.splitlines():
                    fields=l.split(b'\t')
                    stage=chr(fields[0][0])
                    if stage=='A':
                        e=0.;i=-1;count=0
                    else:
                        s,xyz=fields[4:]
                        # Both are saved. The same full-precision coordinates must
                        # yield identical readout regardless of observer role.
                        k=(s,xyz)
                        if k not in index:
                            index[k]=len(states)
                            states.append(np.fromstring(s,sep=' '))
                            coord.append(np.fromstring(xyz,sep=' ',dtype=np.int32))
                        e=float(fields[2]);i=index[k];count=int(fields[3])
                    events.append((arm_no,worker,ord(stage),int(fields[1]),i,count))
                    energies.append(e)
    arrays={k:np.ascontiguousarray(v).T for k,v in [('conf',np.array(states,dtype='<f8')),('xyz',np.array(coord,dtype='<i4')),
                    ('event',np.array(events,dtype='<i4'))]}
    arrays['energy']=np.array(energies,dtype='<f8')
    arrays['arms']=np.array(arms)
    arrays['trace_sha256']=np.array(hashed)
    # The nearest earlier structure in dyadically growing prefix blocks is a
    # predictor solely for lossless compression. Its index and the full signed
    # integer residual recover every coordinate exactly.
    xyz=arrays['xyz']
    count=xyz.shape[1]
    parents=np.arange(count,dtype=np.int32)-1
    sketch=np.ascontiguousarray(xyz[::max(1,xyz.shape[0]//12)].T,dtype=np.float64)
    for left in (2**k for k in range(count.bit_length())):
        right=min(count,left*2)
        if left<right:
            parents[left:right]=cKDTree(sketch[:left]).query(sketch[left:right])[1]
    residual=xyz.copy()
    residual[:,1:]-=xyz[:,parents[1:]]
    arrays['xyz']=np.vstack((parents,residual))
    package=io.BytesIO()
    with zipfile.ZipFile(package,'w') as archive:
        for name,a in arrays.items():
            b=io.BytesIO()
            np.save(b,np.ascontiguousarray(a),allow_pickle=False)
            member=zipfile.ZipInfo(name+'.npy.xz')
            archive.writestr(member,lzma.compress(b.getvalue(),preset=4))
    data=package.getvalue()
    for n,start in enumerate(range(0,len(data),950000)):
        (out/f'{cell}.trace.{n:02d}.part').write_bytes(data[start:start+950000])
    return dict(cell=cell,events=len(events),unique_states=len(states),workers=len(hashed))

def pack(work,out,jobs):
    out.mkdir(parents=True)
    cells=sorted(p.name for p in (work/'parent-parent-native').iterdir())
    with ProcessPoolExecutor(jobs) as pool:rows=list(pool.map(pack_cell,[(work,out,cell) for cell in cells]))
    (out/'summary.json').write_text(json.dumps(rows,indent=2)+'\n')

def unpack(out,cell,name):
    data=b''.join(p.read_bytes() for p in sorted(out.glob(f'{cell}.trace.*.part')))
    with zipfile.ZipFile(io.BytesIO(data)) as archive:
        a=np.load(io.BytesIO(lzma.decompress(archive.read(name+'.npy.xz'))),allow_pickle=False)
    if name=='xyz':
        parents,a=a[0],a[1:]
        for left in (2**k for k in range(len(parents).bit_length())):
            right=min(len(parents),2*left)
            a[:,left:right]+=a[:,parents[left:right]]
    return a

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ('work','out'):p.add_argument(arg,type=Path)
    p.add_argument('--jobs',type=int,default=2)
    pack(**vars(p.parse_args()))
