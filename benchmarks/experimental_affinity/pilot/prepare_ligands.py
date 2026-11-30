"""Audit Sage assignments for all frozen ligands and prepare the first directed edge."""
import argparse
import json
from pathlib import Path

import numpy as np
from openff.toolkit import ForceField, Molecule
from openff.toolkit.utils.toolkits import AmberToolsToolkitWrapper
from openff.units import unit
from rdkit import Chem
from rdkit.Chem import AllChem

HERE = Path(__file__).resolve().parent


def main(output):
    output.mkdir()
    spec = json.loads((HERE / "selection.json").read_text())
    originals = list(Chem.SDMolSupplier(str(HERE / "inputs/showcase.sdf"), removeHs=False))
    field = ForceField("openff-2.2.1.offxml")
    ff14 = field.get_parameter_handler("Electrostatics")
    lj = field.get_parameter_handler("vdW")
    checks = {"forcefield": "openff-2.2.1.offxml", "coulomb14": str(ff14.scale14),
              "lj14": str(lj.scale14), "charge": "AmberTools AM1-BCC", "ligands": {}}
    with Chem.SDWriter(str(output / "ligands.sdf")) as writer:
        for name, smiles, pdb in spec["series"]:
            # Select a pose without the binding data or calculated energy.
            source_idx = next((i for i, mol in enumerate(originals)
                               if mol.GetProp("_Name") == name), None)
            if source_idx is not None:
                rd = originals[source_idx]
            else:
                rd = Chem.AddHs(Chem.MolFromSmiles(smiles))
                if AllChem.EmbedMolecule(rd, randomSeed=92940) != 0:
                    raise ValueError(name)
            canonical = Chem.MolToSmiles(Chem.RemoveHs(rd), isomericSmiles=True)
            if canonical != Chem.MolToSmiles(Chem.MolFromSmiles(smiles)) or Chem.GetFormalCharge(rd):
                raise ValueError("Identity or charge differs: " + name)
            rd.SetProp("_Name", name)
            mol = Molecule.from_rdkit(rd, hydrogens_are_explicit=True, allow_undefined_stereo=False)
            mol.assign_partial_charges("am1bcc", toolkit_registry=AmberToolsToolkitWrapper(),
                                       use_conformers=mol.conformers)
            charges = np.asarray(mol.partial_charges.m_as(unit.elementary_charge))
            assert abs(charges.sum()) < 1e-6 and np.isfinite(charges).all()
            labels = field.label_molecules(mol.to_topology())[0]
            system = field.create_openmm_system(mol.to_topology(), charge_from_molecules=[mol])
            if system.getNumParticles() != rd.GetNumAtoms():
                raise ValueError("Unparameterized atoms in " + name)
            checks["ligands"][name] = {
                "pdb": pdb, "smiles": canonical, "inchikey": Chem.MolToInchiKey(rd),
                "source_record_zero_based": source_idx,
                "geometry_role": "aligned showcase pose" if source_idx is not None else "coverage only; generated conformer",
                "atoms": system.getNumParticles(), "formal_charge": 0, "constraints": system.getNumConstraints(),
                "partial_charges_e": charges.tolist(),
                "assigned_terms": {handler: {"records": len(items),
                                             "parameter_ids": sorted({str(item.id) for item in items.values()})}
                                   for handler, items in labels.items()}
            }
            if name in spec["first_edge"]:
                for atom, q in zip(rd.GetAtoms(), charges):
                    atom.SetDoubleProp("PartialCharge", float(q))
                Chem.CreateAtomDoublePropertyList(rd, "PartialCharge")
                writer.write(rd)
    (output / "parameter_coverage.json").write_text(json.dumps(checks, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    main(p.parse_args().output)
