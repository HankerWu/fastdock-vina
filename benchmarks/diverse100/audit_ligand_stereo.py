"""Post-freeze diagnostic of undefined graph stereo versus the input and measured geometry."""

import argparse
import csv
import json
from pathlib import Path

from rdkit import Chem


def centers(molecule):
    return dict(
        Chem.FindMolChiralCenters(
            molecule, includeUnassigned=True, useLegacyImplementation=False
        )
    )


def stereo_in_coordinates(mol, coords):
    result = Chem.Mol(mol)
    result.RemoveAllConformers()
    c = Chem.Conformer(mol.GetNumAtoms())
    for index, point in enumerate(coords):
        c.SetAtomPosition(index, point)
    result.AddConformer(c)
    Chem.AssignStereochemistryFrom3D(result, replaceExistingTags=True)
    return centers(result)


def audit(row, root):
    f = root / "complexes" / row["target"] / row["pdb"]
    mol = Chem.MolFromSmiles(row["smiles"])
    cc = centers(mol)
    ref = json.loads((f / "reference.json").read_text())
    serial = {
        int(l[6:11]): [float(l[i : i + 8]) for i in (30, 38, 46)]
        for l in (f / "ligand.pdbqt").read_text().splitlines()
        if l.startswith(("ATOM", "HETATM"))
    }
    model = stereo_in_coordinates(mol, [serial[i] for i in ref["serials"]])
    observed = stereo_in_coordinates(mol, ref["references"][0])
    return {
        "target": row["target"],
        "pdb": row["pdb"],
        "component": row["component"],
        "graph_centers": len(cc),
        "undefined_centers": sum(label == "?" for label in cc.values()),
        "undefined_details_input_to_observed": "|".join(
            f"{i}:{mol.GetAtomWithIdx(i).GetSymbol()}:{model.get(i)}>{observed.get(i)}"
            for i, label in cc.items()
            if label == "?"
        ),
        "defined_input_to_observed_mismatch": "|".join(
            f"{i}:{model.get(i)}>{observed.get(i)}"
            for i, label in cc.items()
            if label != "?" and model.get(i) != observed.get(i)
        ),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("complexes", type=Path)
    p.add_argument("prepared", type=Path)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    with a.complexes.open() as f:
        rows = [audit(r, a.prepared) for r in csv.DictReader(f)]
    with a.out.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
