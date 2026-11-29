"""Rebuild CA2 water, metal, anionic ligand and bound/unbound reference inputs."""
import argparse
import csv
import gzip
import hashlib
import json
import sys
import tarfile
from collections import defaultdict
from pathlib import Path

import gemmi
import numpy as np
from rdkit import Chem
from scipy.spatial.distance import cdist

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from acquire import get
from apo import ca, transform
from prepare import prepare_ligand, protein, xyz

SOURCES = {
    "4G0C.pdb.gz": "625f93ed07d85de37f413f8b66e92bc20d314826d9d523de51b335368eb8eec8",
    "3TMJ.pdb.gz": "1aa3a0f1c4dc916df9bf1c78276345024c16f7793ea1f710794c7bd8ba772e39",
    "AZM.cif": "9afddb10dce8ffc0a481c46ee659eae0adfc75e42eb92388a5d4165d49ec7445",
}


def dump(path, obj):
    path.write_text(json.dumps(obj, indent=2, sort_keys=True) + "\n")


def anionic_ccd(source, path):
    doc = gemmi.cif.read_file(str(source))
    block = doc.sole_block()
    for tag, field in (("_chem_comp_atom.", "atom_id"), ("_chem_comp_bond.", "atom_id_2")):
        table = block.get_mmcif_category(tag)
        keep = [i for i, name in enumerate(table[field]) if name != "HN12"]
        if len(keep) != len(table[field]) - 1:
            raise ValueError("Missing N1 second hydrogen")
        if tag == "_chem_comp_atom.":
            table["charge"][table["atom_id"].index("N1")] = "-1"
        block.set_mmcif_category(tag, {k: [v[i] for i in keep] for k, v in table.items()})
    descriptors = block.get_mmcif_category("_pdbx_chem_comp_descriptor.")
    for i, typ in enumerate(descriptors["type"]):
        if typ == "SMILES_CANONICAL":
            descriptors["descriptor"][i] = "CC(=O)Nc1nnc(S(=O)(=O)[NH-])s1"
    block.set_mmcif_category("_pdbx_chem_comp_descriptor.", descriptors)
    doc.write_file(str(path))


def waters(lines, ref, offset):
    groups = defaultdict(list)
    for line in lines:
        if line.startswith("HETATM") and line[17:20] in ("DOD", "HOH"):
            groups[line[17:27]].append(line)
    audit, atoms = [], []
    for label, group in groups.items():
        oxygen = [l for l in group if l[76:78].strip() == "O"]
        hydrogens = [l for l in group if l[76:78].strip() in ("D", "H")]
        if not oxygen:
            continue
        nearest = float(cdist([xyz(l) for l in oxygen], ref).min())
        if nearest > 6:
            continue
        reason = ""
        angle = None
        if len(oxygen) != 1 or len(hydrogens) != 2 or len({l[12:16] for l in hydrogens}) != 2:
            reason = "ambiguous O/H count"
        elif any(l[16] != " " for l in group) or float(oxygen[0][54:60]) != 1 or any(float(l[54:60]) < .5 for l in hydrogens):
            reason = "occupancy/alternate location"
        else:
            vec = np.array([xyz(l) for l in hydrogens]) - xyz(oxygen[0])
            norm = np.linalg.norm(vec, axis=1)
            angle = float(np.degrees(np.arccos(np.clip(vec[0] @ vec[1] / np.prod(norm), -1, 1))))
            if min(norm) < .75 or max(norm) > 1.25 or not 85 <= angle <= 125:
                reason = "water geometry"
        audit.append(dict(residue=label, nearest_A=nearest, angle=angle, excluded=reason))
        if not reason:
            for line, atom_type, charge in [(oxygen[0], "OA", -.834), *[(h, "HD", .417) for h in hydrogens]]:
                serial = offset + len(atoms) + 1
                name = line[12:16].replace("D", "H") if atom_type == "HD" else line[12:16]
                atoms.append(f"HETATM{serial:5d} {name} HOH{line[20:66]}    {charge:6.3f} {atom_type}")
    if not atoms:
        raise ValueError("No complete oriented water meets the registered criteria")
    return audit, atoms


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    a.cache.mkdir(exist_ok=True, parents=True)
    a.output.mkdir(exist_ok=True, parents=True)
    for name, sha in SOURCES.items():
        root = "https://files.rcsb.org/" + ("ligands/download/" if name.endswith(".cif") else "download/")
        path = get(a.cache, name, root + name)
        if hashlib.sha256(path.read_bytes()).hexdigest() != sha:
            raise ValueError("Source digest mismatch: " + name)
    lines = {k: gzip.open(a.cache / (k + ".pdb.gz"), "rt").read().splitlines() for k in ("4G0C", "3TMJ")}
    def polymer_heavy(ls):
        return [l for l in ls if l.startswith(("ATOM  ", "HETATM")) and l[76:78].strip() not in ("H", "D")]
    holo = [l for l in polymer_heavy(lines["4G0C"]) if l[17:27] == "AZM A 302 "]
    deposited = {l[12:16].strip(): xyz(l) for l in holo}
    if len(deposited) != 13:
        raise ValueError("AZM heavy atom mapping")
    observed_d = [l[12:16].strip() for l in lines["4G0C"] if l.startswith("HETATM") and l[17:20] == "AZM" and l[76:78].strip() == "D"]
    if set(observed_d) != {"DN4", "DN11"}:
        raise ValueError("Experimental protonation evidence changed")
    anionic_ccd(a.cache / "AZM.cif", a.cache / "AZM_anion.cif")
    ligand = prepare_ligand(a.cache / "AZM_anion.cif", [deposited], a.output / "ligand.pdbqt")
    reference = np.array(ligand["mapped"])
    n1_index, = np.nonzero(np.all(reference[0] == deposited["N1"], axis=1))[0]
    if len(reference) != 2 or Chem.GetFormalCharge(Chem.MolFromSmiles(ligand["canonical_smiles"])) != -1:
        raise ValueError("Charge or graph symmetry mismatch")
    rot, shift, reg = transform(ca(lines["4G0C"], "A"), ca(lines["3TMJ"], "A"), reference[0])
    reg.update(rotation=rot.tolist(), translation=shift.tolist())
    audit = dict(sources=SOURCES, ligand_smiles=ligand["canonical_smiles"], observed_deuteriums=observed_d,
                 n1_serial=ligand["serial"][n1_index], alignment=reg, receivers={})
    tasks = []
    for pdb, refs in (("4G0C", reference), ("3TMJ", reference @ rot + shift)):
        ls = lines[pdb]
        dummy = [l[:30] + "".join(f"{v:8.3f}" for v in ((np.array(xyz(l)) @ rot + shift) if pdb=="3TMJ" else xyz(l))) + l[54:] for l in holo]
        heavy = polymer_heavy(ls)
        dry, qc = protein(dummy, heavy, ls, {"chain":"A"})
        zn, = [xyz(l) for l in heavy if l[17:20].strip()=="ZN"]
        if len(qc["metal"]) != 1:
            raise ValueError("Catalytic Zn missing")
        wat, atoms = waters(ls, refs[0], len(dry.splitlines()))
        audit["receivers"][pdb] = dict(zn=zn, waters=wat, retained_chains=qc["retained_chains"],
                                       projected_n1_zn_A=float(np.linalg.norm(refs[0,n1_index]-zn)))
        dump(a.output/(pdb+".json"),dict(serials=ligand["serial"],references=refs.tolist()))
        for state in ("dry","wet"):
            rec = pdb+"_"+state+".pdbqt"
            (a.output/rec).write_text(dry + ("\n".join(atoms)+"\n" if state == "wet" else ""))
            tasks.append(dict(task_id="CA2_"+pdb+"_"+state,target="CA2",family="metalloenzyme",split="exposed_control",
                              task_type="cognate" if pdb=="4G0C" else "apo",receptor=rec,ligand="ligand.pdbqt",
                              reference=pdb+".json",query="4G0C",receiver=pdb,
                              **{"center_"+ax:v for ax,v in zip("xyz",refs[0].mean(axis=0))},size_x=24,size_y=24,size_z=24))
    with (a.output/"tasks.csv").open("w") as f:
        w=csv.DictWriter(f,fieldnames=tasks[0].keys(),lineterminator="\n");w.writeheader();w.writerows(tasks)
    dump(a.output/"preparation.json", audit)


if __name__ == "__main__":
    main()
