"""Independent Kabsch/deposited-PDB reader and two-run release reproduction."""
import csv
import hashlib
import io
import itertools
import json
from pathlib import Path
import tarfile

import numpy as np

HERE = Path(__file__).resolve().parent


def load_tar(path):
    with tarfile.open(path) as archive:
        return {Path(m.name).as_posix():archive.extractfile(m).read() for m in archive if m.isfile()}


def physical_reference():
    data=load_tar(HERE.parent/'stage_local_structure/external/inputs.tar.xz')
    def blob(name):
        return next(v for k,v in data.items() if k.endswith(name))
    infos, atoms = [], []
    for pdb in ('1X7R','1QKT'):
        info=json.loads(blob(pdb+'/metadata.json'))
        infos.append(info)
        ca={}
        for line in blob(pdb+'/'+pdb+'.pdb').decode().splitlines():
            if line.startswith('ATOM  ') and line[12:16].strip()=='CA' and line[16] in ' A' and line[21]==info['chain']:
                ca[(line[22:27],line[17:20])]=np.array([float(line[j:j+8]) for j in (30,38,46)])
        atoms.append(ca)
    names=sorted(k for k in atoms[0].keys() & atoms[1].keys()
                 if all(np.linalg.norm(ca[k]-meta['center'])<14 for ca,meta in zip(atoms,infos)))
    x,y=[np.stack([ca[k] for k in names]) for ca in atoms]
    u,_,vt=np.linalg.svd((x-x.mean(0)).T @ (y-y.mean(0)))
    rot=u @ np.diag([1.,1.,np.linalg.det(u @ vt)]) @ vt
    ref=(np.array(infos[0]['mapped'])-x.mean(0))@rot+y.mean(0)
    return infos[0]['serial'], ref, len(names)


def poses(pdb, serial):
    records=[]
    for model in pdb.decode().split('ENDMDL')[:-1]:
        coords={int(l[6:11]):[float(l[j:j+8]) for j in (30,38,46)]
                for l in model.splitlines() if l.startswith(('ATOM  ','HETATM'))}
        records.append(np.asarray([coords[k] for k in serial]))
    return records


def main():
    serial,ref,nca=physical_reference()
    raw=load_tar(HERE/'raw.tar.xz')
    rerun=load_tar(HERE/'repeat/raw.tar.xz')
    assert sorted(raw)==sorted(rerun)
    measured={}
    for name,v in raw.items():
        if name.endswith(('.pdbqt','.tsv')):
            assert v==rerun[name],name
        if name.endswith('.pdbqt'):
            xyz=poses(v,serial)
            measured[name.removesuffix('.pdbqt')]=[np.sqrt(np.square(p-ref).sum(-1).mean(-1).min()) for p in xyz]
    mode=list(csv.DictReader((HERE/'results/modes.csv').open()))
    error=max(abs(measured[r['run']][int(r['rank'])-1]-float(r['rmsd_A'])) for r in mode)
    assert error<1e-10,len(mode)
    events=list(csv.DictReader((HERE/'results/events.csv').open()))
    selected=[x for x in events if x['kind']=='blocked_near']
    clouds=[]
    for r in selected:
        data=raw[f'last_trial-{r["key"]}-native.pdbqt']
        clouds.append(poses(data,serial)[2])
        assert hashlib.sha256(data).hexdigest()==r['pdbqt_sha256']
        assert r['common_rank']==r['published_rank']=='3'
    diameter=max(np.sqrt(np.square(x-y).sum(-1).mean()) for x,y in itertools.combinations(clouds,2))
    results=dict(ca_atoms=nca,chemical_maps=len(ref),matched_runs=len(measured),
                 table_modes_checked=len(mode),max_abs_rmsd_error_A=error,
                 blocked_near=len(selected),different_heavy_xyz=len({p.tobytes() for p in clouds}),
                 largest_pairwise_ordered_heavy_rmsd_A=float(diameter))
    print(json.dumps(results,indent=2))


if __name__=='__main__':
    main()
