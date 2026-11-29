"""Build the CHARMM36 RTOL + RBP4 systems and audit atom correspondence."""

import csv
import gzip
import hashlib
import io
import json
import random
import resource
import sys
import tarfile
import time
from pathlib import Path
from xml.etree import ElementTree

import numpy as np
import openmm as mm
from openmm import app, unit
from rdkit import Chem

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
sys.path.insert(0, str(BENCH / "physical_reference_round"))
sys.path.insert(0, str(BENCH / "optimizer_transition_audit"))
from score import ligand
from measure import reference


def digest(data):
    return hashlib.sha256(data).hexdigest()


def top_lig(ff_root, mol):
    template = ff_root.find("Residues/Residue[@name='RTOL']")
    elements = {a.get("name"): a.get("element") for a in ff_root.find("AtomTypes")}
    topology = app.Topology()
    residue = topology.addResidue("RTOL", topology.addChain("L"), "1")
    atoms, indices, graph = {}, {}, Chem.RWMol()
    for a in template.findall("Atom"):
        name = a.get("name")
        element = elements[a.get("type")]
        atoms[name] = topology.addAtom(name, app.Element.getBySymbol(element), residue)
        indices[name] = graph.AddAtom(Chem.Atom(element))
    for bond in template.findall("Bond"):
        a, b = (bond.get(k) for k in ("atomName1", "atomName2"))
        topology.addBond(atoms[a], atoms[b])
        graph.AddBond(indices[a], indices[b], Chem.BondType.SINGLE)
    # Compare the full H-explicit adjacency matrices with bond orders flattened.
    # CHARMM encodes unsaturation in atom types/dihedrals. Check the actual
    # polyene double bonds separately against the all-trans source molecule.
    query = Chem.RWMol(mol)
    for b in query.GetBonds():
        b.SetBondType(Chem.BondType.SINGLE)
        b.SetStereo(Chem.BondStereo.STEREONONE)
    order = graph.GetMol().GetSubstructMatch(
        query.GetMol()
    )  # RDKit index -> template index
    assert len(order) == len(atoms) == mol.GetNumAtoms() == 51 and len(set(order)) == 51
    names = list(atoms)
    doubles = {
        frozenset([names[order[b.GetBeginAtomIdx()]], names[order[b.GetEndAtomIdx()]]])
        for b in mol.GetBonds()
        if b.GetBondType() == Chem.BondType.DOUBLE
    }
    assert doubles == {
        frozenset(["C" + str(n), "C" + str(n + 1)]) for n in (5, 7, 9, 11, 13)
    }
    assert abs(sum(float(a.get("charge")) for a in template.findall("Atom"))) < 1e-9
    return topology, np.array(order)


def prepare(out):
    start = time.perf_counter(), time.process_time()
    out.mkdir(exist_ok=False, parents=True)
    with tarfile.open(BENCH / "local_response_round/raw.tar.xz") as f:

        def load(name):
            return f.extractfile("./" + name).read()

        case = "1RBP-3FMZ/"
        ids = load(case + "ids.txt").decode().split()
        raw = load("fixtures/3FMZ/chain-A.pdb")
        q, r = [
            json.loads(load("fixtures/" + s + "/preparation.json"))
            for s in ("1RBP", "3FMZ")
        ]
        poses = [load(case + "input/" + uid + ".pdbqt").decode() for uid in ids]
    orig = list(
        csv.DictReader((BENCH / "physical_reference_round/results/poses.csv").open())
    )
    org = {
        p["id"]: p
        for p in orig
        if (p["source"], p["query"], p["receiver"]) == ("historical", "1RBP", "3FMZ")
    }
    assert set(org) == set(ids) and len(ids) == 47
    data = Path(app.__file__).parent / "data"
    sources = ["charmm36.xml", "charmm36/water.xml"]
    xml = ElementTree.parse(data / sources[0]).getroot()
    ff = app.ForceField(*sources)
    first, _ = ligand(poses[0])
    tl, order = top_lig(xml, first)
    assert Chem.MolToSmiles(Chem.RemoveHs(first)) == q["canonical_smiles"]
    heavy = np.array([a.GetIdx() for a in first.GetAtoms() if a.GetAtomicNum() > 1])
    natom = len(order)
    inputs = np.load(BENCH / "physical_reference_round/results/coordinates.npz")
    xyz = []
    for uid, pose in zip(ids, poses):
        co = inputs["1RBP_3FMZ_" + uid] * 0.1
        coords = {
            int(l[6:11]): [float(l[i : i + 8]) for i in (30, 38, 46)]
            for l in pose.splitlines()
            if l.startswith(("ATOM", "HETATM"))
        }
        assert digest(pose.encode()) == org[uid]["pose_sha256"]
        assert np.allclose(
            co[heavy] * 10, [coords[n] for n in q["serial"]], atol=2e-5, rtol=0
        )
        xyz.append(co[np.argsort(order)])
    assert np.allclose(
        first.GetConformer().GetPositions(),
        inputs["1RBP_3FMZ_" + ids[0]],
        atol=3e-5,
        rtol=0,
    )
    p = app.PDBFile(io.StringIO(raw.decode()))
    random.seed(47501)
    # Use one CPU thread for hydrogen preparation and archive the exact output.
    receptor = app.Modeller(p.topology, p.positions)
    variants = receptor.addHydrogens(
        ff, pH=7.0, platform=mm.Platform.getPlatformByName("CPU")
    )
    protein_heavy = [
        a.index for a in receptor.topology.atoms() if a.element.symbol != "H"
    ]
    prior_heavy = [a.index for a in p.topology.atoms() if a.element.symbol != "H"]
    assert len(protein_heavy) == len(prior_heavy)
    np.testing.assert_allclose(
        np.asarray(receptor.positions.value_in_unit(unit.nanometer))[protein_heavy],
        np.asarray(p.positions.value_in_unit(unit.nanometer))[prior_heavy],
        atol=1e-10,
        rtol=0,
    )
    disulfides = [
        (a.residue.id, b.residue.id)
        for a, b in receptor.topology.bonds()
        if a.name == b.name == "SG"
    ]
    assert len(disulfides) == 3
    protein_n = receptor.topology.getNumAtoms()
    prepatch = [str(s) for s in ff.getUnmatchedResidues(receptor.topology)]
    receptor.addSolvent(
        ff, model="tip3p", padding=0.8 * unit.nanometer, neutralize=False
    )
    center = np.array(r["center"]) * 0.1
    xyzp = receptor.positions.value_in_unit(unit.nanometer)
    waters = [s for s in receptor.topology.residues() if s.name == "HOH"]
    retained = [
        s
        for s in waters
        if np.linalg.norm(
            np.array(xyzp[next(a.index for a in s.atoms() if a.element.symbol == "O")])
            - center
        )
        <= 0.8
    ]
    receptor.delete(set(waters) - set(retained))
    assert retained
    wet = app.Modeller(receptor.topology, receptor.positions)
    wet.add(tl, unit.Quantity(np.asarray(xyz[0]), unit.nanometer))
    models = {"wet": wet, "dry": app.Modeller(wet.topology, wet.positions)}
    models["dry"].delete(
        [s for s in models["dry"].topology.residues() if s.name == "HOH"]
    )
    systems = {}
    arrays = dict(
        ligands=np.array(xyz), id=ids, heavy=order[heavy], ref_A=reference(q, r)
    )
    for arm, model in models.items():
        system = ff.createSystem(
            model.topology,
            residueTemplates={list(model.topology.residues())[-1]: "RTOL"},
            nonbondedMethod=app.CutoffNonPeriodic,
            nonbondedCutoff=1.2 * unit.nanometer,
            switchDistance=1.0 * unit.nanometer,
            constraints=None,
            rigidWater=False,
            removeCMMotion=False,
        )
        assert system.getNumConstraints() == 0
        for i, force in enumerate(system.getForces()):
            force.setForceGroup(i)
            if isinstance(force, mm.NonbondedForce):
                force.setReactionFieldDielectric(1.0)
                force.setUseDispersionCorrection(False)
            if isinstance(force, mm.CustomNonbondedForce):
                force.setUseLongRangeCorrection(False)
        payload = mm.XmlSerializer.serialize(system).encode()
        (out / (arm + ".xml.gz")).write_bytes(gzip.compress(payload, mtime=0))
        file = io.StringIO()
        app.PDBFile.writeFile(model.topology, model.positions, file, keepIds=True)
        (out / (arm + ".pdb.gz")).write_bytes(
            gzip.compress(file.getvalue().encode(), mtime=0)
        )
        base = np.array(model.positions.value_in_unit(unit.nanometer))
        arrays[arm + "_base"] = base
        atoms = list(model.topology.atoms())
        side_res = [
            s
            for s in model.topology.residues()
            if s.name == "MET" and s.id == "73" and s.chain.id == "A"
        ]
        assert len(side_res) == 1
        side = [
            a.index
            for a in side_res[0].atoms()
            if a.element.symbol != "H" and a.name not in {"N", "CA", "C", "O"}
        ]
        for a, b in model.topology.bonds():
            if a.index in side and b.element.symbol == "H":
                side.append(b.index)
            elif b.index in side and a.element.symbol == "H":
                side.append(a.index)
        water = [a.index for a in atoms if a.residue.name == "HOH"]
        lig = list(range(len(atoms) - natom, len(atoms)))
        assert all(atoms[i].residue.name == "RTOL" for i in lig)
        arrays[arm + "_side"] = sorted(side)
        arrays[arm + "_water"] = np.array(water, dtype=int)
        arrays[arm + "_is_heavy"] = [a.element.symbol != "H" for a in atoms]
        systems[arm] = dict(
            sha256=digest(payload),
            atoms=len(atoms),
            forces=[f.getName() for f in system.getForces()],
            side=sorted(atoms[i].name for i in side),
            n_ligand=len(lig),
            n_water=len(water) // 3,
        )
    np.savez_compressed(out / "inputs.npz", **arrays)
    rec = dict(
        versions=dict(openmm=mm.__version__),
        input_protein_sha256=digest(raw),
        input_pose_ids=ids,
        force_fields={s: digest((data / s).read_bytes()) for s in sources},
        ligand=q["canonical_smiles"],
        template="RTOL",
        ligand_order=order.tolist(),
        receptor_variants=variants,
        n_protein=protein_n,
        water_oxygen_source_ids=[s.id for s in retained],
        systems=systems,
        unmatched_before_terminal_and_disulfide_patches=prepatch,
        preparation_wall_s=time.perf_counter() - start[0],
        preparation_cpu_s=time.process_time() - start[1],
        peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    )
    (out / "preparation.json").write_text(json.dumps(rec, indent=2) + "\n")


if __name__ == "__main__":
    prepare(Path(sys.argv[1]))
