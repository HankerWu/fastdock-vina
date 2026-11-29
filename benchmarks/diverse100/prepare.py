"""Create deterministic cognate structural fixtures for the frozen human target roster."""
import argparse
import concurrent.futures
import csv
import gzip
import hashlib
import json
import os
from collections import defaultdict
from pathlib import Path

import gemmi
import numpy as np
from meeko import MoleculePreparation, PDBQTWriterLegacy, Polymer, ResidueChemTemplates
from rdkit import Chem
from rdkit.Chem import Descriptors, Lipinski
from rdkit.Chem.Scaffolds import MurckoScaffold
from scipy.spatial import cKDTree

from acquire import get, HERE

# Use the repository's tested CCD graph, stereo, ETKDG and complete symmetry mapper.
import sys
sys.path.insert(0, str(Path(os.environ.get('FASTDOCK_ROOT', HERE.parents[1]))/'benchmarks/paired_crossdocking'))
from run import ligand as prepare_ligand

CURATION_ADDITIVES = {'EPE','CXS','Y01','B7G','O4B'}
IGNORE = CURATION_ADDITIVES | set('HOH DOD WAT GOL EDO PEG PGE PG4 1PE P6G P33 P4C PGO MPD TRS MES HEP BME DTT DMS SO4 PO4 BOG BNG NAG MAN FUC BMA GAL GLC ACT ACE ACN PIP CIT CL NA K MG CA ZN MN FE CO NI BR I KCX MSE SEP TPO PTR UNK UNL SDS LMT LMN LDA DDM 2PE PE4 FLC IPA PCT PG0 PGO PLM MYR OLC CLR CHS POP OLA'.split())
METALS = {'ZN':('Zn',2),'MG':('Mg',2),'CA':('Ca',2),'MN':('Mn',2)}
AA = set('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split())
TEMPLATES = None
PREP = None

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def xyz(line):
    return [float(line[i:i+8]) for i in (30,38,46)]

def dump(path, obj):
    path.write_text(json.dumps(obj,sort_keys=True,separators=(',',':'))+'\n')

def pick_components(lines, chain):
    all_atoms = [l for l in lines if l.startswith(('ATOM  ','HETATM')) and l[76:78].strip() not in {'H','D'}]
    target = [l for l in all_atoms if l.startswith('ATOM') and l[21]==chain and l[16] in ' A' and l[17:20] in AA]
    if len(target)<100: raise ValueError('no mapped protein chain')
    frozen_tree = cKDTree([xyz(l) for l in target])
    groups=defaultdict(list)
    for l in all_atoms:
        if l.startswith('HETATM'): groups[l[17:27]].append(l)
    links = {l[s:e] for l in lines if l.startswith('LINK') for s,e in ((17,27),(47,57))
             if l[17:20].strip() not in METALS and l[47:50].strip() not in METALS}
    eligible = []
    for key, ls in groups.items():
        code = key[:3].strip()
        if code in IGNORE or key in links or not 10<=len(ls)<=48: continue
        if any(l[16]!=' ' or float(l[54:60])<.75 for l in ls): continue
        el = [l[76:78].strip() for l in ls]
        if el.count('C')<6 or set(el)-{'C','O','S','N','F','CL','BR','I','P'}: continue
        idx = {i for ids in frozen_tree.query_ball_point([xyz(l) for l in ls],4.5) for i in ids}
        contacts={target[i][22:27] for i in idx}
        if len(contacts)<4: continue
        eligible.append((-len(contacts),key,ls))
    if not eligible: raise ValueError('no full occupancy eligible organic noncovalent ligand on mapped chain')
    return sorted(eligible), all_atoms

def protein(lig, all_atoms, lines, row):
    coords = [xyz(l) for l in lig]
    tree = cKDTree(coords)
    distances = tree.query([xyz(l) for l in all_atoms])[0]
    selected = {l[21] for l,d in zip(all_atoms,distances) if d<=8 and l.startswith('ATOM') and l[17:20] in AA}
    chain = row['chain']
    if chain not in selected: raise ValueError('reference ligand outside target')
    if any(d<2.05 for l,d in zip(all_atoms,distances) if l.startswith('ATOM') and l[16] in ' A'):
        raise ValueError('possible covalent link or protein heavy atom clash below 2.05 A')
    near_res = {l[17:27] for l,d in zip(all_atoms,distances) if d<=8 and l.startswith('ATOM')}
    atoms = [l for l in all_atoms if l.startswith('ATOM') and l[17:20] in AA and l[21] in selected and l[16] in ' A']
    # Every experimental heavy atom in the pocket must remain represented.
    # Meeko's residue templates add hydrogens; missing local side chains are rejected.
    metals=[]; water=set(); other=set()
    for l,d in zip(all_atoms,distances):
        if l[17:27] == lig[0][17:27] or not l.startswith('HETATM'): continue
        code=l[17:20].strip()
        if code in ('HOH','DOD'):
            if d<=3.5: water.add(l[17:27])
        elif code in METALS and d<=10:
            if float(l[54:60])<.75 or l[16] not in ' A': raise ValueError('ambiguous proximal metal')
            metals.append(l)
        elif d<=5.0: other.add(code)
    if other: raise ValueError('excluded proximal nonwater components '+','.join(sorted(other)))
    # Reject a nearby unresolved segment if an endpoint of a coordinate break borders the pocket.
    bychain=defaultdict(list)
    for l in atoms:
        if l[12:16].strip()=='CA': bychain[l[21]].append(l)
    for vals in bychain.values():
        for a,b in zip(vals,vals[1:]):
            if np.linalg.norm(np.array(xyz(a))-xyz(b))>5 and min(tree.query([xyz(a),xyz(b)])[0])<=8:
                raise ValueError('unresolved pocket backbone segment')
    global TEMPLATES, PREP
    if TEMPLATES is None:
        TEMPLATES=ResidueChemTemplates.create_from_defaults()
        PREP=MoleculePreparation()
    block='\n'.join(l[:16]+' '+l[17:] for l in atoms)+'\nEND\n'
    poly=Polymer.from_pdb_string(block,TEMPLATES,PREP,allow_bad_res=True)
    rigid,_=PDBQTWriterLegacy.write_from_polymer(poly)
    kept={(l[12:16].strip(),l[17:27]) for l in rigid.splitlines() if l.startswith(('ATOM','HETATM'))}
    missing=sorted({(l[12:16].strip(),l[17:27]) for l in atoms if l[17:27] in near_res}-kept)
    if missing: raise ValueError('missing prepared pocket heavy atom '+str(missing[:3]))
    # Template matching may accept incomplete or disconnected residue models; count deposited
    # heavy atoms against the full standard residue inventory in the 8 A shell.
    side_counts=dict(zip('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(),
                         (5,11,8,8,6,9,9,4,10,8,8,9,8,11,7,6,7,14,12,7)))
    resatoms=defaultdict(set)
    for l in atoms:
        if l[17:27] in near_res: resatoms[l[17:27]].add(l[12:16].strip())
    if any(len(names-{'OXT'})!=side_counts[k[:3]] for k,names in resatoms.items()):
        raise ValueError('incomplete deposited pocket heavy atoms')
    atomlines=[l for l in rigid.splitlines() if l.startswith(('ATOM','HETATM'))]
    for l in metals:
        label,charge=METALS[l[17:20].strip()]
        atomlines.append(l[:6]+f'{len(atomlines)+1:5d}'+l[11:66]+f'    {charge:6.3f} {label}')
    ca={l[22:27].strip()+':'+l[17:20]:xyz(l) for l in bychain[chain]}
    pocket = sorted({l[17:27] for l,d in zip(all_atoms,distances) if l.startswith('ATOM') and d<=5})
    return '\n'.join(atomlines)+'\n', dict(ca=ca, retained_chains=sorted(selected), waters_within_3p5=len(water), metal=[l[17:27] for l in metals], contact_residues=pocket, asu_standard_protein=True)

def one(row,cache,out,existing):
    pdb=row['pdb']; raw=cache/(pdb+'.pdb.gz')
    if not raw.exists():
        raw=get(cache,pdb+'.pdb.gz','https://files.rcsb.org/download/'+pdb+'.pdb.gz')
    lines=gzip.decompress(raw.read_bytes()).decode().splitlines()
    if any(l.startswith('MODEL') for l in lines): raise ValueError('multiple models')
    refs,all_atoms=pick_components(lines,row['chain'])
    # Only one physical site per PDB. Try distinct components, skipping repeated symmetry-related copies.
    seen=set(); reasons=[]
    for _, key, ls in refs:
        code=key[:3].strip()
        if code in seen or (row.get('frozen_component') and row['frozen_component']!=code): continue
        seen.add(code)
        try:
            folder=out/'complexes'/row['target']/pdb
            folder.mkdir(parents=True,exist_ok=True)
            ccd=get(cache,code+'.cif','https://files.rcsb.org/ligands/download/'+code+'.cif')
            ref={l[12:16].strip():xyz(l) for l in ls}
            chem=prepare_ligand(ccd,[ref],folder/'ligand.pdbqt')
            mol=Chem.MolFromSmiles(chem['canonical_smiles'])
            if not mol.GetRingInfo().NumRings() or Chem.MolToInchiKey(mol) in existing:
                raise ValueError('acyclic or duplicate ligand graph')
            rigid, details=protein(ls,all_atoms,lines,row)
            (folder/'receptor.pdbqt').write_text(rigid)
            seq=[l[19:70].split() for l in lines if l.startswith('SEQRES') and l[11]==row['chain']]
            info=dict(**row,**details,component=code, deposition_ligand_id=key,
                      sequence=''.join(gemmi.find_tabulated_residue(n).one_letter_code.strip() or 'X' for s in seq for n in s),
                      center=np.mean(chem['mapped'][0],axis=0).tolist(), inchikey=Chem.MolToInchiKey(mol),
                      smiles=chem['canonical_smiles'], scaffold=MurckoScaffold.MurckoScaffoldSmiles(mol=mol),
                      heavy_atoms=mol.GetNumHeavyAtoms(), rotors=Lipinski.NumRotatableBonds(mol),
                      charge=Chem.GetFormalCharge(mol), logP=Descriptors.MolLogP(mol),
                      pdb_sha256=sha(raw),ccd_sha256=sha(ccd),receptor_sha256=sha(folder/'receptor.pdbqt'),ligand_sha256=sha(folder/'ligand.pdbqt'))
            dump(folder/'reference.json',dict(serials=chem['serial'], references=chem['mapped']))
            dump(folder/'metadata.json',info)
            return info
        except Exception as ex:
            reasons.append(code+': '+str(ex).split('\n')[0][:200])
    raise ValueError(' | '.join(reasons))

def per_target(args):
    rows,cache,out=args
    stamp=out/'status'/f"{rows[0]['target']}.json"
    prior=json.loads(stamp.read_text()) if stamp.exists() else {'passed':[], 'failed':[]}
    keep=[json.loads((out/'complexes'/rows[0]['target']/pdb/'metadata.json').read_text()) for pdb in prior['passed']]
    errors=list(prior['failed'])
    done={m['pdb'] for m in keep}|{f['pdb'] for f in errors}
    for row in rows:
        if len(keep)>=2: break
        if row['pdb'] in done: continue
        folder=out/'complexes'/row['target']/row['pdb']
        try:
            if (folder/'metadata.json').exists():
                info=json.loads((folder/'metadata.json').read_text())
            else:
                info=one(row,cache,out,{m['inchikey'] for m in keep})
            keep.append(info)
        except Exception as ex:
            errors.append({**row,'stage':'preparation','reason':str(ex).split('\n')[0][:500]})
    dump(stamp,dict(passed=[r['pdb'] for r in keep],failed=errors))
    print(rows[0]['target'],len(keep),len(errors),flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cache',type=Path,required=True); p.add_argument('--out',type=Path,required=True)
    p.add_argument('--workers',type=int,default=4)
    a=p.parse_args(); (a.out/'status').mkdir(exist_ok=True)
    groups=defaultdict(list)
    for r in json.loads((a.out/'candidates.json').read_text()): groups[r['target']].append(r)
    with concurrent.futures.ProcessPoolExecutor(a.workers) as pool:
        list(pool.map(per_target,[(rows,a.cache,a.out) for rows in groups.values()]))
if __name__=='__main__': main()
