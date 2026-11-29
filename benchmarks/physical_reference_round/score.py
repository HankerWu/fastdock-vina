"""All-atom static MMFF94s reference, with no intermolecular cutoff."""

import os

import numpy as np
from meeko import PDBQTMolecule, Polymer, RDKitMolCreate, ResidueChemTemplates
from rdkit import Chem
from rdkit.Chem import AllChem
from scipy.optimize import minimize
from scipy.spatial.distance import cdist


def properties(mol, exponent=1):
    prop = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant="MMFF94s")
    if prop is None:
        raise ValueError("undefined MMFF94s parameter")
    prop.SetMMFFDielectricModel(exponent)
    return prop


def receptor(path):
    if os.environ.get("PYTHONHASHSEED") != "0":
        raise RuntimeError(
            "Set PYTHONHASHSEED=0 for repeatable Meeko residue stitching"
        )
    poly = Polymer.from_pdb_string(
        path.read_text(), ResidueChemTemplates.create_from_defaults(), None
    )
    assert len(poly.monomers) == len(poly.get_valid_monomers())
    mol = poly.stitch()
    Chem.SanitizeMol(mol)
    mol = Chem.AddHs(mol, addCoords=True)
    assert AllChem.MMFFHasAllMoleculeParams(mol)
    return mol


def ligand(model):
    pdbqt = PDBQTMolecule("MODEL 1\n" + model + "ENDMDL\n", skip_typing=True)
    (mol,) = RDKitMolCreate.from_pdbqt_mol(pdbqt)
    conf = mol.GetConformer()
    xyz = conf.GetPositions()
    hs = np.array([a.GetAtomicNum() == 1 for a in mol.GetAtoms()])
    if not hs.any():
        raise ValueError("expected explicit H atoms")
    ff = AllChem.MMFFGetMoleculeForceField(mol, properties(mol), nonBondedThresh=1000)

    # Minimize only H coordinates. Counting calls here exposes the work hidden by
    # an opaque minimizer without modifying the native energy or gradient.
    def value_grad(h):
        xyz[hs] = h.reshape(-1, 3)
        coords = xyz.ravel().tolist()
        return ff.CalcEnergy(coords), np.asarray(ff.CalcGrad(coords)).reshape(-1, 3)[
            hs
        ].ravel()

    result = minimize(
        value_grad,
        xyz[hs].ravel(),
        method="L-BFGS-B",
        jac=True,
        options={"maxiter": 1500, "ftol": 1e-12, "gtol": 1e-5},
    )
    if not result.success:
        raise ValueError(f"H optimization failed: {result.message}")
    xyz[hs] = result.x.reshape(-1, 3)
    for i, point in enumerate(xyz):
        conf.SetAtomPosition(i, point)
    return mol, result.nfev


def parameters(protein, lig):
    joint = Chem.CombineMols(protein, lig)
    prop = properties(joint)
    n = protein.GetNumAtoms()
    q = np.array([prop.GetMMFFPartialCharge(i) for i in range(joint.GetNumAtoms())])
    types = np.array([prop.GetMMFFAtomType(i) for i in range(joint.GetNumAtoms())])
    a, ai, ax = np.unique(types[:n], return_index=True, return_inverse=True)
    b, bi, bx = np.unique(types[n:], return_index=True, return_inverse=True)
    params = np.empty((len(a), len(b), 2))
    for i, k in enumerate(ai):
        for j, l in enumerate(bi):
            params[i, j] = prop.GetMMFFVdWParams(int(k), int(n + l))[2:]
    pairs = params[ax[:, None], bx]
    assert abs(q[:n].sum() - Chem.GetFormalCharge(protein)) < 1e-6
    assert abs(q[n:].sum() - Chem.GetFormalCharge(lig)) < 1e-6
    return pairs[:, :, 0], pairs[:, :, 1], q[:n, None] * q[n:]


def score(protein_xyz, lig, table):
    radius, epsilon, charges = table
    xyz = lig.GetConformer().GetPositions()
    distances = cdist(protein_xyz, xyz)
    ratio = distances / radius
    vdw = float(
        np.sum(
            epsilon * (1.07 / (ratio + 0.07)) ** 7 * (1.12 / (ratio**7 + 0.12) - 2.0)
        )
    )
    row = {"vdw": vdw}
    for exponent in (1, 2):
        elec = float(np.sum(332.0716 * charges / (distances + 0.05) ** exponent))
        intralig = AllChem.MMFFGetMoleculeForceField(
            lig, properties(lig, exponent), nonBondedThresh=1000
        ).CalcEnergy()
        row.update(
            {
                f"elec{exponent}": elec,
                f"internal{exponent}": intralig,
                f"mmff{exponent}": intralig + vdw + elec,
            }
        )
    return row


def direct_check(protein, lig, estimated):
    # Same atom indices and bonds at both positions. A distant copy excludes
    # every interpartner pair when the native force field constructs its list.
    joint = Chem.CombineMols(protein, lig)
    n = protein.GetNumAtoms()
    far = Chem.Conformer(joint.GetConformer())
    for i in range(n, joint.GetNumAtoms()):
        x, y, z = far.GetAtomPosition(i)
        far.SetAtomPosition(i, (x + 3000.0, y, z))
    bound_xyz = joint.GetConformer().GetPositions()
    far_xyz = far.GetPositions()
    assert cdist(bound_xyz[:n], bound_xyz[n:]).max() < 1000
    assert cdist(far_xyz[:n], far_xyz[n:]).min() > 1000
    far_id = joint.AddConformer(far, assignId=True)
    result = {}
    for exponent in (1, 2):
        props = properties(joint, exponent)
        e = []
        for conf in (0, far_id):
            ff = AllChem.MMFFGetMoleculeForceField(
                joint,
                props,
                nonBondedThresh=1000,
                confId=conf,
                ignoreInterfragInteractions=False,
            )
            e.append(ff.CalcEnergy())
            del ff
        error = e[0] - e[1] - estimated["vdw"] - estimated[f"elec{exponent}"]
        result.update(
            {
                f"joint{exponent}": e[0],
                f"separated{exponent}": e[1],
                f"error{exponent}": error,
            }
        )
        if abs(error) > 1e-4:
            raise ValueError(f"MMFF joint-coordinate reference error {error} kcal/mol")
    return result
