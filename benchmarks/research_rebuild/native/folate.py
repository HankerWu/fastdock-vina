"""Prepare specified folates and run the secondary direct-ITC panel with fixed microstates."""
import argparse
import importlib.metadata
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from meeko import MoleculePreparation, PDBQTWriterLegacy
from rdkit import Chem
from rdkit.Chem import AllChem
from run import ARMS, D100, HERE, launch, panel_run, prepare, sha

DRUGS = ("folic_acid", "aminopterin", "methotrexate", "pemetrexed")


def ligand(name, inputs):
    source = json.loads((HERE / "folr1" / (name + ".json")).read_text())["PropertyTable"]["Properties"][0]
    mol = Chem.RWMol(Chem.MolFromSmiles(source["SMILES"]))
    if Chem.MolToInchiKey(mol) != source["InChIKey"]:
        raise ValueError(name)
    acids = mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3](=[OX1])[OX2H1]"))
    if len(acids) != 2:
        raise ValueError("Expected two carboxylic acids in " + name)
    for _, _, idx in acids:
        oxygen = mol.GetAtomWithIdx(idx)
        oxygen.SetFormalCharge(-1)
        oxygen.SetNumExplicitHs(0)
        oxygen.SetNoImplicit(True)
    Chem.SanitizeMol(mol)
    smiles = Chem.MolToSmiles(mol)
    mol = Chem.AddHs(mol)
    settings = AllChem.ETKDGv3()
    settings.randomSeed = 410017
    if AllChem.EmbedMolecule(mol, settings) != 0:
        raise ValueError("Embedding failed: " + name)
    status = AllChem.MMFFOptimizeMolecule(mol, mmffVariant="MMFF94s", maxIters=1000)
    if status != 0:
        raise ValueError(f"MMFF status {status} for {name}")
    pdbqt, ok, message = PDBQTWriterLegacy.write_string(MoleculePreparation().prepare(mol)[0])
    if not ok:
        raise ValueError(message)
    path = inputs / (name + ".pdbqt")
    path.write_text(pdbqt)
    return dict(compound=name, cid=source["CID"], inchikey=source["InChIKey"], model_smiles=smiles,
                charge=Chem.GetFormalCharge(mol), prepared_sha256=sha(path), filename=path.name)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("controls", type=Path)
    p.add_argument("candidate", type=Path)
    p.add_argument("--jobs", type=int, default=3)
    a = p.parse_args()
    work = a.work.resolve()
    external = prepare(work)[0]
    binaries = {k: Path(v).resolve() for k, v in json.loads(a.controls.read_text()).items() if k in ARMS}
    binaries.update(iid=a.candidate.resolve(), halton=a.candidate.resolve())
    hashes = {k: sha(v) for k, v in binaries.items()}
    for row in panel_run.rows(D100 / "engine_lock.csv"):
        if row["engine"] in hashes and row["elf_sha256"] != hashes[row["engine"]]:
            raise ValueError("Control hash mismatch")
    prepared = [ligand(name, work / "inputs") for name in DRUGS]
    (work / "folate_preparation.json").write_text(json.dumps({
        "versions": {pkg: importlib.metadata.version(pkg) for pkg in ("rdkit", "meeko")},
        "molecules": prepared}, indent=2) + "\n")
    labels = panel_run.rows(D100 / "holdout_round/assay/folr1_itc.csv")
    jobs = []
    for item in prepared:
        drug = item["compound"]
        task = dict(task_id="4LRH_" + drug, target="FOLR1", receptor=external["receptor"], ligand=item["filename"],
                    compound=drug, assay="Wibowo_direct_ITC", endpoint="Kd",
                    observations=[r for r in labels if r["ligand"].replace(" ", "_") == drug])
        box = [str(v) for k in ("center", "size") for axis in "xyz"
               for v in ("--" + k + "_" + axis, external[k + "_" + axis])]
        for seed in (89513, 89527):
            jobs.extend(("affinity", task, arm, seed, box) for arm in ARMS)
    with ThreadPoolExecutor(a.jobs) as pool:
        list(pool.map(lambda job: launch(job, work, binaries, hashes, 900), jobs))


if __name__ == "__main__":
    main()
