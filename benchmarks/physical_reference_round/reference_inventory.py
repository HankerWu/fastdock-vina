"""Audit the failed joint-minus-isolated reference convention on its first failing direction."""

import argparse
import json
import time
from pathlib import Path

from evaluate import pools
from rdkit import Chem
from rdkit.Chem import AllChem
from score import ligand, properties, receptor

TERM_FLAGS = {
    "bonded": (
        "SetMMFFBondTerm",
        "SetMMFFAngleTerm",
        "SetMMFFStretchBendTerm",
        "SetMMFFTorsionTerm",
        "SetMMFFOopTerm",
    ),
    "vdw": ("SetMMFFVdWTerm",),
    "elec": ("SetMMFFEleTerm",),
}


def energy(mol, enabled):
    p = properties(mol)
    for flags in TERM_FLAGS.values():
        for f in flags:
            getattr(p, f)(f in enabled)
    return AllChem.MMFFGetMoleculeForceField(
        mol, p, nonBondedThresh=1000, ignoreInterfragInteractions=False
    ).CalcEnergy()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("candidate_dir", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("output", type=Path)
    opt = parser.parse_args()
    opt.work.mkdir(exist_ok=False)
    start = time.perf_counter(), time.process_time()
    for fx, q, r, ref, active, jobs, hashes in pools(opt.work, opt.candidate_dir):
        if (q["pdb"], r["pdb"]) != ("1RBP", "3FMZ"):
            continue
        uid = min(uid for s, uid, _ in jobs if s == "historical")
        mol, _ = ligand(active[uid])
        rec = receptor(fx / "3FMZ" / "chain-A.pdb")
        joint = Chem.CombineMols(rec, mol)
        break
    typ = Chem.MolFromSmarts("[!$(*#*)&!D1]~[!$(*#*)&!D1]")
    results = {"id": uid, "direction": "1RBP->3FMZ", "inventory": {}, "energies": {}}
    combined_p = properties(joint)
    for name, obj, start_idx in (
        ("receptor", rec, 0),
        ("ligand", mol, rec.GetNumAtoms()),
        ("joint", joint, 0),
    ):
        native = obj.GetSubstructMatches(typ)
        full = obj.GetSubstructMatches(typ, maxMatches=100000)
        p = properties(obj)
        charge_error = max(
            abs(
                p.GetMMFFPartialCharge(i)
                - combined_p.GetMMFFPartialCharge(i + start_idx)
            )
            for i in range(obj.GetNumAtoms())
        )
        assert all(
            p.GetMMFFAtomType(i) == combined_p.GetMMFFAtomType(i + start_idx)
            for i in range(obj.GetNumAtoms())
        )
        assert all(
            (a.GetFormalCharge(), a.GetChiralTag())
            == (
                joint.GetAtomWithIdx(i + start_idx).GetFormalCharge(),
                joint.GetAtomWithIdx(i + start_idx).GetChiralTag(),
            )
            for i, a in enumerate(obj.GetAtoms())
        )
        results["inventory"][name] = {
            "capped": len(native),
            "uncapped": len(full),
            "max_charge_error": charge_error,
            "capped_ligand_central_bonds": sum(
                i >= rec.GetNumAtoms() for i, j in native
            )
            if name == "joint"
            else None,
        }
    for group, flags in TERM_FLAGS.items():
        values = [energy(obj, flags) for obj in (mol, rec, joint)]
        results["energies"][group] = {
            "ligand": values[0],
            "receptor": values[1],
            "joint": values[2],
            "residual": values[2] - values[1] - values[0],
        }
    results["ligand_torsion_only"] = energy(mol, ("SetMMFFTorsionTerm",))
    assert (
        abs(results["energies"]["bonded"]["residual"] + results["ligand_torsion_only"])
        < 1e-6
    )
    results.update(
        wall_s=time.perf_counter() - start[0], cpu_s=time.process_time() - start[1]
    )
    opt.output.write_text(json.dumps(results, indent=2) + "\n")
