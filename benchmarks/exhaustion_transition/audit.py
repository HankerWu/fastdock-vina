"""Independently reconstruct every released RMSD, first fork, and stage from archived coordinates."""
import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import tarfile
import tempfile
import numpy as np

from run_panel_traces import HERE,panel
from evaluate import references,read
from pack import unpack

def line(arr):
    return ' '.join(format(x,'.17g') for x in arr)

def identity(r):
    return '-'.join(r[k] for k in ('query','receiver','seed'))

def evaluate(out,write=False):
    packed=out/'traces'
    cells=read(out/'cells.csv')
    ranks=defaultdict(list)
    for r in read(out/'ranks.csv'):ranks[r['experiment'],r['key']].append(r)
    by=defaultdict(dict)
    for r in cells:by[identity(r)][r['experiment']]=r
    assert len(by)==20 and len(cells)==280
    roots=HERE.parent
    native={}
    for role,where,arm in [('parent-parent-native',roots/'fork_structure/fixed','parent'),
                            ('prior-prior-native',roots/'rebaseline_search/preimage','candidate'),
                            ('prior-prior-native-quenched',roots/'rebaseline_search/quenched','stable')]:
        native[role]={identity(r):r for r in read(where/'cells.csv') if r['arm']==arm and r['cohort']=='reciprocal'}
    extra=read(HERE/'control/untouched.csv')
    for k,origin in [('transition-transition-native','preimage'),('transition-transition-native-quenched','quenched')]:
        native[k]={identity(r):r for r in extra if r['origin']==origin}
    fork=[];stages=[];recover=[];trace_count=0;rank_count=0;worst=0
    transfer=[]
    with tempfile.TemporaryDirectory() as td:
        fixtures=list(panel.panel(Path(td)))
        specs={f"{s[2]['pdb']}-{s[3]['pdb']}-{s[5]}":s for s in fixtures if s[0]=='reciprocal'}
        for cell,rows in sorted(by.items()):
            _,inp,q,r,_,seed,_=specs[cell]
            ref=references(q,r)
            serial=q['serial']
            record=[int(l[6:11]) for l in (inp/q['pdb']/'ligand.pdbqt').read_text().splitlines()
                    if l.startswith(('ATOM  ','HETATM')) and l[77:].strip() not in ('H','HD','HS')]
            order=[record.index(i) for i in serial]
            heads=unpack(packed,cell,'event').T
            energy=unpack(packed,cell,'energy')
            xyz=unpack(packed,cell,'xyz').T.reshape(-1,len(order),3)
            coords=xyz[:,order,:]*.001
            rms=np.sqrt(np.minimum.reduce([((coords-target)**2).sum(axis=2).mean(axis=1) for target in ref]))
            conf=unpack(packed,cell,'conf').T
            paths=unpack(packed,cell,'arms')
            sig={(a,int(w)):(int(n),h) for a,w,n,h in unpack(packed,cell,'trace_sha256')}
            # Cached output lexemes are shared by identical states across arms.
            cart_text=[' '.join(str(i) for i in v.flatten()) for v in xyz]
            conf_text=list(map(line,conf))
            byrun={}
            with tarfile.open(packed/(cell+'.cli.tar.xz')) as t:
                for role_no,arm in enumerate(paths):
                    row=rows[arm];key=row['key']
                    pdb=t.extractfile(f'{arm}/{key}.pdbqt').read()
                    assert hashlib.sha256(pdb).hexdigest()==row['pool_sha256']
                    assert t.extractfile(f'{arm}/{key}.log').read()
                    scores=[]
                    for model in pdb.decode().split('ENDMDL'):
                        coord={int(l[6:11]):[float(l[i:i+8]) for i in (30,38,46)] for l in model.splitlines() if l.startswith(('ATOM  ','HETATM'))}
                        if coord:
                            cr=np.array([coord[i] for i in serial])
                            val=float(np.sqrt(((ref-cr)**2).sum(axis=2).mean(axis=1)).min())
                            sc=float(next(l for l in model.splitlines() if l.startswith('REMARK VINA RESULT:')).split()[3])
                            reference=ranks[arm,key][len(scores)]
                            assert sc==float(reference['score']) and int(reference['rank'])==len(scores)+1
                            worst=max(worst,abs(val-float(reference['rmsd'])))
                            scores.append(val)
                    rank_count+=len(scores)
                    worst=max(worst,abs(scores[0]-float(row['first'])),abs(min(scores)-float(row['best'])),
                              abs(min(scores[:5])-float(row['best5'])))
                    events=[];stage_sets=defaultdict(list);usage=defaultdict(int)
                    for worker in range(1,4):
                        mask=(heads[:,0]==role_no)&(heads[:,1]==worker)
                        h=hashlib.sha256();sz=0;steps=defaultdict(dict)
                        for (_,_,code,step,idx,cnt),e in zip(heads[mask],energy[mask],strict=True):
                            k=chr(code)
                            steps[step][k]=(int(idx),e,int(cnt))
                            l=f'{k}\t{step}'
                            if k!='A':
                                l+=f'\t{e:.17g}\t{cnt}\t{conf_text[idx]}\t {cart_text[idx]}'
                                stage_sets[k].append(rms[idx])
                                usage[k]+=cnt
                            else:stage_sets[k].append(rms[steps[step]['H'][0]])
                            data=(l+'\n').encode();sz+=len(data);h.update(data)
                        assert (sz,h.hexdigest())==sig[arm,worker],(cell,arm,worker)
                        assert sorted(steps)==list(range(len(steps)))
                        trace_count+=1
                        events.append(steps)
                        for i,s in steps.items():
                            if 'N' in s:
                                prev=steps[i-1]
                                assert prev['Q'][0]==s['P'][0]
                                base_idx,probe_idx,original_idx=prev['H'][0],s['P'][0],s['N'][0]
                                dis=lambda a,b:np.sqrt((((xyz[a]-xyz[b])*.001)**2).sum(axis=1))
                                from_base=dis(base_idx,probe_idx);from_random=dis(original_idx,probe_idx)
                                transfer.append(dict(cell=cell,arm=arm,worker=worker,step=i,trial=prev['Q'][2],
                                    base_rms=float(np.sqrt(np.mean(from_base**2))),base_max=from_base.max(),
                                    random_rms=float(np.sqrt(np.mean(from_random**2))),accepted=int('A' in s),
                                    predecessor_accepted=int('A' in prev),hunt_evals=s['H'][2],
                                    hunt_rms=rms[s['H'][0]],saved=int('S' in s)))
                    byrun[arm]=events
                    assert not row['hunt_evals'] or int(row['hunt_evals'])==usage['H']
                    assert not row['second_evals'] or int(row['second_evals'])==usage['S']
                    rstage=dict(cell=cell,target=q['target'],arm=arm)
                    for k in ('P','H','A','S'):
                        rstage[k+'_n']=len(stage_sets[k]);rstage[k+'_min']=min(stage_sets[k])
                        rstage[k+'_near_n']=sum(v<=2 for v in stage_sets[k])
                    stages.append(dict(rstage,top1=scores[0],pool_oracle=min(scores),hunt_EG=usage['H'],save_EG=usage['S'],
                                       transferred=len(stage_sets['N']),queued=len(stage_sets['Q'])))
                    if arm in native:
                        for k in ['pool_sha256','modes','hunt_evals','second_evals','explicit_evals']:
                            assert row[k]==native[arm][cell][k],(arm,cell,k)
            for a in ('parent','prior','transition'):
                seq=byrun[f'{a}-{a}-native'];dup=byrun[f'{a}-{a}-schedule']
                assert seq==dup
            for donor,mode in [('prior','schedule'),('parent','schedule'),('transition','schedule'),('parent','absolute')]:
                a=f'prior-{donor}-{mode}';b=f'transition-{donor}-{mode}'
                for j,(old,new,parent) in enumerate(zip(byrun[a],byrun[b],byrun['parent-parent-native'],strict=True)):
                    assert len(old)==len(new)
                    if mode=='absolute':
                        assert len(old)==len(parent)
                        for n,s in old.items():
                            assert np.array_equal(conf[s['P'][0]],conf[parent[n]['P'][0]])
                            if 'N' not in new[n]:assert np.array_equal(conf[s['P'][0]],conf[new[n]['P'][0]])
                    i=next((n for n,s in new.items() if 'N' in s),None)
                    for n in range(len(new) if i is None else i):
                        assert {k:s for k,s in new[n].items() if k!='Q'}==old[n],(cell,donor,mode,j,n)
                    if i is not None:
                        assert old[i]['P']==new[i]['N']
                    fork.append(dict(cell=cell,donor=donor,mode=mode,worker=j+1,
                        first_native_replaced=i,identical_prefix=len(new) if i is None else i,
                        old_accepted=None if i is None else int('A' in old[i]),
                        new_accepted=None if i is None else int('A' in new[i]),
                        old_hunt_rms=None if i is None else rms[old[i]['H'][0]],
                        new_hunt_rms=None if i is None else rms[new[i]['H'][0]],
                        old_accepts_after=None if i is None else sum('A' in old[k] for k in range(i+1,len(old))),
                        new_accepts_after=None if i is None else sum('A' in new[k] for k in range(i+1,len(new)))))
            for donor,mode in [('own','native'),('prior','schedule'),('parent','schedule'),('transition','schedule'),('parent','absolute')]:
                a='prior-prior-native' if mode=='native' else f'prior-{donor}-{mode}'
                b='transition-transition-native' if mode=='native' else f'transition-{donor}-{mode}'
                upstream,prior,new=(float(rows[k]['best']) for k in ('parent-parent-native',a,b))
                recover.append(dict(cell=cell,donor=donor,mode=mode,upstream=upstream,prior=prior,transition=new,
                                    reachable=int(upstream<=2),missed=int(upstream<=2<prior),rescued=int(upstream<=2<prior and new<=2),
                                    lost=int(upstream<=2 and prior<=2<new)))
    assert worst<1e-9 and trace_count==840
    # Earlier independent observer traced the same complete native post-hunt paths.
    old={(identity(r),r['role']):r for r in read(roots/'rebaseline_search/trajectories/stages.csv')}
    for s in stages:
        if s['arm'] not in ('prior-prior-native','prior-prior-native-quenched'):continue
        ref=old[s['cell'],'quenched' if s['arm'].endswith('quenched') else 'preimage']
        for k,n in [('H','hunt'),('S','save'),('A','accepted')]:
            assert s[k+'_n']==int(ref[n+'_count']) and abs(s[k+'_min']-float(ref[n+'_best']))<1e-10
    outpath=out if write else Path(tempfile.mkdtemp())
    for name,values in [('stages.csv',stages),('forks.csv',fork),('transfers.csv',transfer),('recovery.csv',recover)]:
        panel.csvfile(outpath/name,values)
        if not write:assert (outpath/name).read_bytes()==(out/name).read_bytes(),name
    receipt=dict(runs=len(cells),workers=trace_count,published_ranks=rank_count,max_rmsd_disagreement_A=worst,
         common_tape_worker_pairs=len(fork),handoffs=len(transfer),runs_with_untouched_controls=100)
    if write:(out/'verification.json').write_text(json.dumps(receipt,indent=2)+'\n')
    else:assert json.loads((out/'verification.json').read_text())==receipt
    print(json.dumps(receipt))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('out',nargs='?',type=Path,default=HERE/'results')
    p.add_argument('--write',action='store_true')
    evaluate(**vars(p.parse_args()))
