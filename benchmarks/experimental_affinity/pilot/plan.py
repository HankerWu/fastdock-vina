"""Serialize two explicitly directed OpenFE Transformations with one common atom map."""
from pathlib import Path
import argparse
import json
from math import isclose

from openfe import ChemicalSystem, ProteinComponent, SmallMoleculeComponent, SolventComponent, Transformation
from openfe.protocols.openmm_rfe import RelativeHybridTopologyProtocol
from openff.units import unit
from kartograf import KartografAtomMapper
from rdkit import Chem

HERE = Path(__file__).resolve().parent


def plan(profile, direction, output, ligands):
    spec = json.loads((HERE / "selection.json").read_text())
    models = list(Chem.SDMolSupplier(str(ligands), removeHs=False))
    assert [m.GetProp("_Name") for m in models] == spec["first_edge"]
    if direction == "reverse":
        models.reverse()
    a, b = [SmallMoleculeComponent.from_rdkit(model) for model in models]
    for model in (a.to_rdkit(), b.to_rdkit()):
        if not isclose(sum(atom.GetDoubleProp("PartialCharge") for atom in model.GetAtoms()), 0, abs_tol=1e-6):
            raise ValueError("Incomplete or non-neutral charges")
    mapper = KartografAtomMapper(map_hydrogens_on_hydrogens_only=True)
    mapping = next(mapper.suggest_mappings(a, b))
    atom_map = mapping.componentA_to_componentB
    if any(models[0].GetAtomWithIdx(i).GetAtomicNum() != models[1].GetAtomWithIdx(j).GetAtomicNum()
           for i, j in atom_map.items()):
        raise ValueError("Element change on shared scaffold")
    if sum(models[0].GetAtomWithIdx(i).GetAtomicNum() == 6 for i in atom_map) != 6:
        raise ValueError("Incomplete shared benzene ring")
    budget = spec["profiles"][profile]
    settings = RelativeHybridTopologyProtocol.default_settings()
    settings.forcefield_settings.small_molecule_forcefield = "openff-2.2.1"
    settings.thermo_settings.temperature = spec["temperature_kelvin"] * unit.kelvin
    settings.integrator_settings.timestep = budget["timestep_fs"] * unit.femtosecond
    settings.protocol_repeats = budget.get("repeats", budget.get("repeats_per_direction"))
    settings.simulation_settings.equilibration_length = budget["equilibration_ps"] * unit.picosecond
    settings.simulation_settings.production_length = budget["production_ps"] * unit.picosecond
    settings.simulation_settings.time_per_iteration = budget["iteration_ps"] * unit.picosecond
    settings.simulation_settings.minimization_steps = budget["minimization_steps"]
    settings.lambda_settings.lambda_windows = budget["windows"]
    settings.simulation_settings.n_replicas = budget["windows"]
    if profile == "startup":
        settings.engine_settings.compute_platform = "cpu"
        settings.output_settings.checkpoint_interval = budget["iteration_ps"] * unit.picosecond
        settings.output_settings.positions_write_frequency = budget["iteration_ps"] * unit.picosecond
    protocol = RelativeHybridTopologyProtocol(settings)
    protein = ProteinComponent.from_pdb_file(str(HERE / "inputs/protein.pdb"))
    solvent = SolventComponent(ion_concentration=spec["added_NaCl_molar"] * unit.molar)
    output.mkdir()
    for leg, common in [("complex", {"solvent": solvent, "protein": protein}), ("solvent", {"solvent": solvent})]:
        states = [ChemicalSystem({**common, "ligand": ligand}, name=f"{ligand.name}_{leg}") for ligand in (a, b)]
        tx = Transformation(stateA=states[0], stateB=states[1], mapping=mapping,
                            protocol=protocol, name=f"{a.name}_to_{b.name}_{leg}")
        tx.to_json(file=output / f"{leg}.json")
    (output / "atom_map.json").write_text(json.dumps({"direction": [a.name, b.name],
        "indices": "zero-based SDF atom indices", "common": atom_map,
        "A_only": sorted(set(range(models[0].GetNumAtoms())) - set(atom_map)),
        "B_only": sorted(set(range(models[1].GetNumAtoms())) - set(atom_map.values()))}, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("profile", choices=["startup", "production"])
    p.add_argument("direction", choices=["forward", "reverse"])
    p.add_argument("output", type=Path)
    p.add_argument("--ligands", type=Path, default=HERE / "prepared/ligands.sdf")
    plan(**vars(p.parse_args()))
