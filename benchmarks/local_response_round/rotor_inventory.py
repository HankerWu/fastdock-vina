"""Identify the native MMFF components responsible for a whole-system audit residual."""

import argparse
import json
from pathlib import Path
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from scipy.spatial.transform import Rotation
from methyl import receptor, ligand, properties, xyz, atom_lines, save


def components(work, out, check):
    case = work / "5TBM-4GHI"
    cp = work / "fixtures/4GHI/chain-A.pdb"
    rec = receptor(cp)
    lig, _ = ligand((case / "input" / (check["id"] + ".pdbqt")).read_text())
    R = rec.GetConformer().GetPositions()

    def at(name):
        line = next(
            l
            for l in atom_lines(cp.read_text())
            if l[12:16].strip() == name and l[17:26] == "ILE A 337"
        )
        return int(np.linalg.norm(R - xyz(line), axis=1).argmin())

    cg, cb = at("CG2"), at("CB")
    hs = [
        a.GetIdx()
        for a in rec.GetAtomWithIdx(cg).GetNeighbors()
        if a.GetAtomicNum() == 1
    ]
    unit = (R[cg] - R[cb]) / np.linalg.norm(R[cg] - R[cb])
    angle = np.deg2rad(check["angle_deg"])
    H = Rotation.from_rotvec(angle * unit).apply(R[hs] - R[cg]) + R[cg]
    joint = Chem.CombineMols(rec, lig)
    result = {}
    terms = ("Bond", "Angle", "StretchBend", "Oop", "Torsion", "VdW", "Ele")
    for term in terms:
        energies = {}
        for name, mol, ignore in (
            ("joint", joint, False),
            ("joint_turn_off_inter", joint, True),
            ("receiver", rec, True),
            ("receiver_including_interfragment_pairs", rec, False),
        ):
            prop = properties(mol)
            for key in terms:
                getattr(prop, "SetMMFF" + key + "Term")(key == term)
            ff = AllChem.MMFFGetMoleculeForceField(
                mol, prop, nonBondedThresh=1000, ignoreInterfragInteractions=ignore
            )
            coords = mol.GetConformer().GetPositions()
            init = ff.CalcEnergy(coords.ravel().tolist())
            coords[hs] = H
            energies[name] = ff.CalcEnergy(coords.ravel().tolist()) - init
            del ff
        result[term] = energies
        print(term, energies, flush=True)
    save(out, result)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for a in ("work", "out", "check"):
        p.add_argument(a, type=Path)
    args = p.parse_args()
    components(args.work, args.out, json.loads(args.check.read_text()))
