"""Summarize the frozen structural population without docking outputs."""
import argparse
import csv
import json
from collections import Counter
from pathlib import Path
import numpy as np

def read(path):
    with path.open() as f:return list(csv.DictReader(f))

def counts(rows,k):
    return dict(sorted(Counter(r[k] for r in rows).items()))

def quantiles(values):
    if not values: return {}
    return dict(zip(('minimum','p10','median','p90','maximum'),(round(float(x),5) for x in np.quantile(values,[0,.1,.5,.9,1]))))

def describe(folder,validation=None):
    targets=read(folder/'targets.csv'); tasks=read(folder/'tasks.csv'); complex_rows=read(folder/'complexes.csv')
    pairs=[r for r in read(folder/'similarity.csv') if r['both_selected']=='1']
    candidates=read(folder/'candidate_pool.csv'); alignment=list(json.loads((folder/'alignments.json').read_text()).values())
    out=dict(unique_accessions=len({r['uniprot'] for r in targets}),structures=len(complex_rows),
        unique_pdb_ids=len({r['pdb'] for r in complex_rows}),tasks=len(tasks),task_type=counts(tasks,'task_type'),
        targets_per_category=counts(targets,'category'),target_split=counts(targets,'split'),tasks_per_target=counts(targets,'tasks'),
        contact_shell_metal_structures=sum(bool(r['metals']) for r in complex_rows),
        proximal_water_observed_structures=sum(int(r['waters_within_3p5'])>0 for r in complex_rows),
        nonzero_CCD_formal_charge_structures=sum(int(r['charge'])!=0 for r in complex_rows),
        unique_inchikey=len({r['inchikey'] for r in complex_rows}),unique_murcko=len({r['scaffold'] for r in complex_rows}),
        unique_pfam_accessions=len({pf for r in targets for pf in r['pfam'].split('|') if pf}),
        selection_candidates=len(candidates),distinct_downloaded_PDB=len({r['pdb'] for r in candidates if r['available_pdb_sha256']}),
        candidate_disposition=counts(candidates,'status'),method=counts(complex_rows,'method'),
        receptor_ligand_descriptors={k:quantiles([float(r[k]) for r in complex_rows]) for k in ('resolution','heavy_atoms','rotors','logP','charge','contact_residues_target','contact_ca_diameter_A','open_rays_fraction','hydrophobic_contact_fraction','charged_contact_count','min_protein_heavy_contact_A')},
        selected_target_pairs=len(pairs),relation={k:quantiles([float(r[k]) for r in pairs if r[k]!='']) for k in ('global_sequence_identity','max_pocket_histogram_jaccard')},
        cross_fit_rmsd_A=quantiles([r['c_alpha_rmsd'] for r in alignment]),
        aligned_CA_count=quantiles([len(r['pairs']) for r in alignment]),
        cross_shell_Jaccard=quantiles([r['contact_residue_jaccard'] for r in alignment]))
    if validation is not None:
        recs=read(validation)
        out['wwPDB_ligand_validation']={'status':counts(recs,'status'),'rscc_distribution':quantiles([float(r['rscc']) for r in recs if r['rscc']]),'rscc_below_0p80':[(r['target'],r['pdb'],r['rscc']) for r in recs if r['rscc'] and float(r['rscc'])<.8]}
    return out

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('release',type=Path);p.add_argument('out',type=Path)
    p.add_argument('--validation',type=Path);a=p.parse_args()
    a.out.write_text(json.dumps(describe(a.release,a.validation),indent=2,sort_keys=True)+'\n')
