"""Build an outcome-blind, category-balanced release and exact protein-frame references."""
import argparse
import csv
import hashlib
import gzip
import itertools
import json
import math
import os
import re
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

import gemmi
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.distance import pdist

from roster import DEFAULT_ROSTER, add_roster_argument, read_roster

def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()

def write_csv(path, rows):
    if not rows: return
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def dump(path,obj):
    path.write_text(json.dumps(obj,separators=(',',':'),sort_keys=True)+'\n')

def aa(name): return gemmi.find_tabulated_residue(name).one_letter_code.strip() or 'X'

@lru_cache(maxsize=512)
def gemmi_residues(sequence):
    # Gemmi's BLOSUM62 table indexes PDB monomer names, not one-letter strings.
    alphabet={c:gemmi.expand_one_letter(c,gemmi.ResidueKind.AA) for c in set(sequence)}
    return [alphabet[c] for c in sequence]

def ordered_ca(m):
    def key(k):
        s=k.split(':')[0]; i,j=re.fullmatch(r'(-?\d+)(.*)',s).groups()
        return int(i),j
    keys=sorted(m['ca'],key=key)
    seq=''.join(aa(k.split(':')[1]) for k in keys)
    return keys,seq

def transform(s,r):
    sk,ss=ordered_ca(s); rk,rs=ordered_ca(r)
    aln=gemmi.align_string_sequences(gemmi_residues(ss),gemmi_residues(rs),[],gemmi.AlignmentScoring('b'))
    left,right=aln.add_gaps(ss,1),aln.add_gaps(rs,2)
    si=ri=-1; pairs=[]
    for a,b in zip(left,right):
        si+=a!='-'; ri+=b!='-'
        if a!='-' and a==b:
            x=np.asarray(s['ca'][sk[si]]);y=np.asarray(r['ca'][rk[ri]])
            if np.linalg.norm(x-s['center'])<14 and np.linalg.norm(y-r['center'])<14:
                pairs.append((sk[si],rk[ri]))
    if len(pairs)<12: raise ValueError('insufficient aligned pocket CA pairs')
    def shell(m): return {k[5:].strip()+':'+k[:3] for k in m['contact_residues'] if k[4]==m['chain']}
    sc,rc=shell(s),shell(r)
    overlap=sum(a in sc and b in rc for a,b in pairs)
    shell_jaccard=overlap/(len(sc)+len(rc)-overlap)
    if overlap<3 or shell_jaccard<.2: raise ValueError('different ligand contact sites after protein sequence alignment')
    x=np.array([s['ca'][a] for a,b in pairs]);y=np.array([r['ca'][b] for a,b in pairs])
    cov=(x-x.mean(0)).T@(y-y.mean(0)); u,_,vt=np.linalg.svd(cov)
    u[:,-1]*=np.sign(np.linalg.det(u@vt)); rot=u@vt; trans=y.mean(0)-x.mean(0)@rot
    rms=np.linalg.norm(x@rot+trans-y)/math.sqrt(len(x))
    off=np.linalg.norm(np.asarray(s['center'])@rot+trans-r['center'])
    if rms>2.0 or off>6: raise ValueError(f'cross-reference outside QC: CA RMSD={rms:.3f}, center separation={off:.3f}')
    return rot,trans,dict(contact_residue_jaccard=shell_jaccard,shared_contact_residues=overlap,pairs=pairs,rotation=rot.tolist(),translation=trans.tolist(),c_alpha_rmsd=float(rms),transformed_centroid_displacement=float(off))

def pocket(m,path):
    classes={k:i for i,group in enumerate(('AVILMP','FYW','KRH','DE','NQSTC','G')) for k in group}
    counts=Counter(); residues=[]; coord=[]
    for k in m['contact_residues']:
        if k[4]!=m['chain']: continue
        key=k[5:].strip()+':'+k[:3]
        if key in m['ca']:
            residues.append(aa(k[:3]));coord.append(m['ca'][key])
    for (a,x),(b,y) in itertools.combinations(zip(residues,np.asarray(coord)),2):
        i,j=sorted((classes[a],classes[b]))
        bin=min(7,int(np.linalg.norm(x-y)//2))
        counts[(i,j,bin)]+=1
    rxyz=np.array([[float(l[i:i+8]) for i in (30,38,46)] for l in path.read_text().splitlines() if l.startswith(('ATOM','HETATM')) and l.split()[-1] not in {'H','HD'}])
    tree=cKDTree(rxyz)
    k=np.arange(64); z=(k+.5)*2/64-1; phase=k*(np.pi*(3-np.sqrt(5)))
    directions=np.column_stack((np.sqrt(1-z*z)*np.cos(phase),np.sqrt(1-z*z)*np.sin(phase),z))
    points=np.asarray(m['center'])+directions[:,None,:]*np.arange(1,13)[None,:,None]
    escape=(tree.query(points.reshape(-1,3))[0].reshape(64,12)>1.7).all(axis=1).mean()
    return counts,dict(contact_residues_target=len(coord),contact_ca_diameter_A=round(float(max(pdist(coord),default=0)),3),hydrophobic_contact_fraction=round(sum(a in 'AVILMFWYP' for a in residues)/max(1,len(coord)),4),charged_contact_count=sum(a in 'KRDE' for a in residues),open_rays_fraction=round(float(escape),4))

def similarity(a,b):
    keys=a.keys()|b.keys()
    return sum(min(a[k],b[k]) for k in keys)/max(1,sum(max(a[k],b[k]) for k in keys))

def split_targets(targets, family_info, historical, pocket_fps, roster, selected):
    parent={m:m for m in targets}
    def root(x):
        while parent[x]!=x: x=parent[x]
        return x
    pairs=[]
    for a,b in itertools.combinations(sorted(targets),2):
        ma,mb=targets[a],targets[b]
        fa,fb=family_info[roster[a]['uniprot']],family_info[roster[b]['uniprot']]
        seqA,seqB=fa['sequence'],fb['sequence']
        seq=gemmi.align_string_sequences(gemmi_residues(seqA),gemmi_residues(seqB),[],gemmi.AlignmentScoring('b')).match_count/max(len(seqA),len(seqB))
        pf=sorted(set(fa['pfam'])&set(fb['pfam']))
        pk=max((similarity(pocket_fps[x['pdb'],a],pocket_fps[y['pdb'],b]) for x,y in itertools.product(ma,mb)),default=-1)
        sf={x['scaffold'] for x in ma}&{x['scaffold'] for x in mb}
        linked=bool(pf or seq>=.40 or pk>=.65 or sf)
        if linked: parent[root(b)]=root(a)
        pairs.append(dict(target_a=a,target_b=b,both_selected=int(a in selected and b in selected),global_sequence_identity=round(seq,5),max_pocket_histogram_jaccard=round(pk,5) if pk>=0 else '',shared_pfam='|'.join(pf),shared_murcko='|'.join(sorted(sf)),same_component_direct=int(linked)))
    comps=defaultdict(list)
    for k in targets: comps[root(k)].append(k)
    splits={}; isolated=[]
    for members in comps.values():
        members.sort()
        if any(historical[k] for k in members):
            for k in members: splits[k]='historical_exposure' if historical[k] else 'new_development'
        else: isolated.append(members)
    n=sum(len(c) for c in isolated); fill=0
    for ix,members in enumerate(sorted(isolated,key=lambda c:hashlib.sha256((','.join(c)).encode()).hexdigest())):
        label='provisional_holdout' if fill<min(n//2,20) else ('new_validation' if ix%2==0 else 'new_development')
        if label=='provisional_holdout': fill+=len(members)
        for k in members:splits[k]=label
    return splits,pairs,sorted([sorted(c) for c in comps.values()])

def min_protein_distance(m, cache):
    lines=gzip.decompress((cache/(m['pdb']+'.pdb.gz')).read_bytes()).decode().splitlines()
    def xyz(line):return [float(line[i:i+8]) for i in (30,38,46)]
    atoms=[l for l in lines if l.startswith(('ATOM','HETATM')) and l[76:78].strip() not in ('H','D') and l[16] in ' A']
    protein=[xyz(l) for l in atoms if l.startswith('ATOM')]
    lig=[xyz(l) for l in atoms if l.startswith('HETATM') and l[17:27]==m['deposition_ligand_id']]
    return float(cKDTree(protein).query(lig)[0].min())

def build(out,freeze,n,cache,roster_path=DEFAULT_ROSTER):
    roster={r['target']:r for r in read_roster(roster_path)}
    freeze.mkdir(parents=True,exist_ok=True)
    families=json.loads((out/'families.json').read_text())
    hist_doc=json.loads((out/'history.json').read_text())
    reviewed=json.loads((out/'history_extra.json').read_text())
    hist_doc['reviewed_exposure']=reviewed
    history={t:r['status'] in {'human_historical_exposure','screened_before_docking','nonhuman_homolog'} for t,r in reviewed.items()}
    missing=set(roster)-reviewed.keys()
    if missing:
        raise ValueError('Missing historical exposure review for: '+', '.join(sorted(missing)))
    cand=defaultdict(list); excluded=[]
    for stamp in sorted((out/'status').glob('*.json')):
        t=stamp.stem
        if t not in roster:
            raise ValueError(f'{stamp} belongs to a different roster; use a release-specific work directory')
        for pdb in json.loads(stamp.read_text())['passed']:
            folder=out/'complexes'/t/pdb
            m=json.loads((folder/'metadata.json').read_text())
            if any(m[k]!=roster[t][k] for k in ('target','uniprot','family')):
                raise ValueError(f'{folder} metadata disagrees with the supplied roster')
            f=families[m['uniprot']]
            if m['component'] in {'EPE','CXS','Y01','B7G','O4B'}:
                excluded.append((t,pdb,'CCD confirms buffer, sterol additive, crown ether or detergent '+m['component'])); continue
            m['min_protein_heavy_contact_A']=min_protein_distance(m,cache)
            if m['min_protein_heavy_contact_A']<2.05:
                excluded.append((t,pdb,'protein heavy-atom contact <2.05 A, possible undocumented covalent bond or overlap')); continue
            if 'error' in f or not f['pfam']:
                excluded.append((t,pdb,'missing verified human gene or Pfam')); continue
            cand[t].append(m)
    cross={}; count={}; tasks=[]; aligned={}; strata=defaultdict(list)
    for t,ms in sorted(cand.items()):
        count[t]=len(ms)
        for s,r in itertools.permutations(ms,2):
            try:
                rot,tr,details=transform(s,r)
                cross[t,s['pdb'],r['pdb']]=(rot,tr,details);count[t]+=1
            except ValueError as ex: excluded.append((t,s['pdb']+'_'+r['pdb'],str(ex)))
        strata[ms[0]['family']].append(t)
    for family in strata: strata[family].sort(key=lambda t:(bool(history[t]),-count[t],hashlib.sha256(t.encode()).hexdigest()))
    picked=[]
    while len(picked)<n and any(strata.values()):
        for category in sorted(strata):
            if strata[category] and len(picked)<n: picked.append(strata[category].pop(0))
    targets={t:cand[t] for t in picked}
    props=[]; fps={}; sources=[]
    for t,ms in targets.items():
        for m in ms:
            folder=out/'complexes'/t/m['pdb']
            fp,pr=pocket(m,folder/'receptor.pdbqt');fps[m['pdb'],t]=fp
            props.append(dict(target=t,**{k:m[k] for k in ('pdb','chain','deposition_ligand_id','component','inchikey','scaffold','smiles','heavy_atoms','rotors','charge','logP','waters_within_3p5','min_protein_heavy_contact_A','resolution','method')},metals='|'.join(m['metal']),**pr))
            sources.append({k:m[k] for k in ('target','uniprot','family','pdb','chain','resolution','method','component','pdb_sha256','ccd_sha256','receptor_sha256','ligand_sha256')})
    anchors={**targets,**{t:cand.get(t,[]) for t in roster if t not in targets and history[t] and 'error' not in families[roster[t]['uniprot']]}}
    for t,ms in anchors.items():
        if t not in targets:
            for m in ms:
                fps[m['pdb'],t]=pocket(m,out/'complexes'/t/m['pdb']/'receptor.pdbqt')[0]
    splits,pairs,components=split_targets(anchors,families,history,fps,roster,targets)
    for t in targets:
        if reviewed[t]['status']=='screened_before_docking':splits[t]='prior_screening'
        if reviewed[t]['status']=='nonhuman_homolog':splits[t]='new_development'
    (out/'references').mkdir(exist_ok=True)
    for t,ms in sorted(targets.items()):
        for s,r in itertools.product(ms,ms):
            sp,sr=s['pdb'],r['pdb']
            srel=Path('complexes')/t/sp; rrel=Path('complexes')/t/sr
            txt=json.loads((out/srel/'reference.json').read_text())
            if sp==sr:
                typ='cognate';ref=srel/'reference.json'
            else:
                if (t,sp,sr) not in cross: continue
                typ='cross'; rot,tr,details=cross[t,sp,sr]
                ref=Path('references')/(t+'_'+sp+'_'+sr+'.json')
                src=np.asarray(txt['references']); new=src@rot+tr
                aligned[t+'_'+sp+'_'+sr]=details
                dump(out/ref,dict(serials=txt['serials'],references=new.tolist()))
            tasks.append(dict(task_id=t+'_'+sp+'_'+sr,target=t,uniprot=s['uniprot'],family=s['family'],split=splits[t],task_type=typ,receptor=str(rrel/'receptor.pdbqt'),ligand=str(srel/'ligand.pdbqt'),reference=str(ref),center_x=round(r['center'][0],6),center_y=round(r['center'][1],6),center_z=round(r['center'][2],6),size_x=26,size_y=26,size_z=26,ligand_pdb=sp,receiver_pdb=sr))
    write_csv(freeze/'tasks.csv',tasks);write_csv(freeze/'complexes.csv',props);write_csv(freeze/'sources.csv',sources)
    write_csv(freeze/'targets.csv',[dict(target=t,uniprot=ms[0]['uniprot'],category=ms[0]['family'],split=splits[t],historical_audit=reviewed[t]['status'],complexes=len(ms),tasks=count[t],pfam='|'.join(families[ms[0]['uniprot']]['pfam'])) for t,ms in sorted(targets.items())])
    write_csv(freeze/'similarity.csv',pairs);dump(freeze/'split_components.json',components)
    dump(freeze/'alignments.json',aligned);dump(freeze/'history.json',hist_doc)
    audit=[]
    for stamp in sorted((out/'status').glob('*.json')):
        status=json.loads(stamp.read_text());audit.extend(status['failed'])
    dump(freeze/'exclusions.json',dict(preparation=audit,release=excluded,panel_cap={k:v for k,v in strata.items() if v},acquisition=json.loads((out/'acquisition_failures.json').read_text())))
    attempts={(r['target'],r['pdb']):'failed_prep' for r in audit}
    for t,p,reason in excluded:
        if len(p)==4: attempts[t,p]='excluded_during_independent_QC'
    for t,ms in cand.items():
        for m in ms: attempts[t,m['pdb']]='selected' if t in targets else 'eligible_not_selected'
    candidate_records=[]
    for r in json.loads((out/'candidates.json').read_text()):
        path=cache/(r['pdb']+'.pdb.gz')
        candidate_records.append({**r,'available_pdb_sha256':sha(path) if path.exists() else '', 'status':attempts.get((r['target'],r['pdb']),'unattempted_after_two_passes')})
    write_csv(freeze/'candidate_pool.csv',candidate_records)
    write_csv(freeze/'annotation_inventory.csv',[dict(target=r['target'],uniprot=r['uniprot'],pdbe_sha256=sha(cache/(r['uniprot']+'.json')) if (cache/(r['uniprot']+'.json')).exists() else '',uniprot_sha256=sha(cache/(r['uniprot']+'.uniprot.json')) if (cache/(r['uniprot']+'.uniprot.json')).exists() else '') for r in roster.values()])
    dump(freeze/'inventory.json',{rel:sha(out/rel) for rel in sorted({r[k] for r in tasks for k in ('ligand','receptor','reference')})})
    print(len(targets),'targets',len(sources),'complexes',len(tasks),'tasks',Counter(splits[t] for t in targets),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cache',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--freeze',type=Path,required=True);p.add_argument('--targets',type=int,default=100)
    add_roster_argument(p)
    a=p.parse_args();build(a.out,a.freeze,a.targets,a.cache,a.roster)
