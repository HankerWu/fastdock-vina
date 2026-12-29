"""Attach ligand-only B_donor parameters to a Meeko PDBQT before docking."""

import argparse
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import rdDistGeom

from prepare_ligand_symmetry import prepared_graph, remark_pairs


PREFIX = "REMARK FASTDOCK PARAM "
ACID = Chem.MolFromSmarts("[#6][CX3](=[O])[OX2H1+0]")


def annotate(text):
    mol, _, _ = prepared_graph(text, allow_macrocycle=True)
    serial = {i - 1: j for i, j in remark_pairs(text.splitlines(), "REMARK SMILES IDX ")}
    rows = []
    for match in mol.GetSubstructMatches(ACID):
        rows.append(f"ACID {serial[match[-1]]}")
    for term in rdDistGeom.GetExperimentalTorsions(mol):
        atoms = [serial[i] for i in term["atomIndices"]]
        coefficients = [float(v) * sign for v, sign in zip(term["V"], term["signs"], strict=True)]
        rows.append("TORSION " + " ".join(map(str, atoms + coefficients)))
    rows.insert(0, f"V1 {len(rows)}")
    body = "".join(line for line in text.splitlines(keepends=True) if not line.startswith(PREFIX))
    return "".join(PREFIX + row + "\n" for row in rows) + body


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ligand", type=Path)
    parser.add_argument("output", type=Path, help="new PDBQT file")
    args = parser.parse_args()
    try:
        result = annotate(args.ligand.read_text())
        with args.output.open("x") as out:
            out.write(result)
    except (OSError, ValueError, RuntimeError) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
