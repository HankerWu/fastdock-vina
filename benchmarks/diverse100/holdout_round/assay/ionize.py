"""Generate explicitly specified carboxylate graphs and preserve deposited chemical identities."""
import csv
from pathlib import Path
import sys
from rdkit import Chem

def main(src,dst):
    acid = Chem.MolFromSmarts("[CX3](=[OX1])[OX2H1]")
    out = []
    with Path(src).open() as f:
        for row in csv.DictReader(f):
            if row["assay"] != "CHEMBL1067317":
                continue
            mol = Chem.RWMol(Chem.MolFromSmiles(row["smiles"]))
            matches = mol.GetSubstructMatches(acid)
            if len(matches) != 2:
                raise ValueError(f"Expected two free carboxyl groups in {row['molecule']}")
            for _, _, ix in matches:
                atom=mol.GetAtomWithIdx(ix)
                atom.SetFormalCharge(-1)
                atom.SetNumExplicitHs(0)
                atom.SetNoImplicit(True)
            Chem.SanitizeMol(mol)
            if Chem.GetFormalCharge(mol)!=-2: raise ValueError(row["molecule"])
            out.append({**row,"source_smiles":row["smiles"],"smiles":Chem.MolToSmiles(mol),
                        "modeled_charge":-2})
    with Path(dst).open("w") as f:
        w=csv.DictWriter(f,fieldnames=list(out[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(out)

if __name__=="__main__":
    main(*sys.argv[1:])
