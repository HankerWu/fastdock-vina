"""Rotate only the implicated methyl hydrogens in the full dry MMFF94s receptor."""

import argparse
import resource
import time
from pathlib import Path
import sys

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from scipy.spatial.transform import Rotation

from experiment import BENCH, xyz
from common import atom_lines, read, save, write

sys.path.insert(0, str(BENCH / "physical_reference_round"))
from score import ligand, parameters, properties, receptor


def calculate(work, out):
    t0 = time.monotonic(), time.process_time()
    out.mkdir(exist_ok=True, parents=True)
    case = work / "5TBM-4GHI"
    recpath = work / "fixtures/4GHI/chain-A.pdb"
    rec = receptor(recpath)
    R = rec.GetConformer().GetPositions()

    def atom(name):
        (line,) = [
            l
            for l in atom_lines(recpath.read_text())
            if l[12:16].strip() == name and l[17:26] == "ILE A 337"
        ]
        d = np.linalg.norm(R - xyz(line), axis=1)
        assert d.min() < 0.001
        return int(d.argmin())

    cg, cb = atom("CG2"), atom("CB")
    hs = [
        a.GetIdx()
        for a in rec.GetAtomWithIdx(cg).GetNeighbors()
        if a.GetAtomicNum() == 1
    ]
    assert len(hs) == 3
    unit = (R[cg] - R[cb]) / np.linalg.norm(R[cg] - R[cb])
    matrices = Rotation.from_rotvec(
        np.deg2rad(np.arange(360))[:, None] * unit
    ).as_matrix()
    H = (R[hs] - R[cg]) @ matrices.transpose(0, 2, 1) + R[cg]
    intra = AllChem.MMFFGetMoleculeForceField(
        rec, properties(rec), nonBondedThresh=1000, ignoreInterfragInteractions=False
    )
    shifted = R.copy()
    selfE = []
    for pos in H:
        shifted[hs] = pos
        selfE.append(intra.CalcEnergy(shifted.ravel().tolist()))
    dself = np.array(selfE) - selfE[0]
    prior = {
        r["id"]: r
        for r in read(BENCH / "physical_reference_round/results/poses.csv")
        if (r["query"], r["receiver"], r["source"]) == ("5TBM", "4GHI", "historical")
    }
    probe = [
        r["id"]
        for r in read(BENCH / "physical_reference_round/results/contacts.csv")
        if r["query"] == "5TBM" and r["scorer"] == "native"
    ][0]
    rows = []
    traces = {}
    checks = {}
    table = None
    for uid, row in sorted(prior.items()):
        lig, _ = ligand((case / "input" / (uid + ".pdbqt")).read_text())
        if table is None:
            radii, epsilon, charges = parameters(rec, lig)
            table = (radii[hs], epsilon[hs], charges[hs])
        radii, epsilon, charges = table
        L = lig.GetConformer().GetPositions()
        d = np.linalg.norm(H[:, :, None, :] - L[None, None, :, :], axis=3)
        x = d / radii
        vdw = epsilon * (1.07 / (x + 0.07)) ** 7 * (1.12 / (x**7 + 0.12) - 2)
        inter = (vdw + 332.0716 * charges / (d + 0.05)).sum(axis=(1, 2))
        delta = dself + (inter - inter[0])
        selected = int(delta.argmin())
        assert abs(delta[0]) < 1e-9
        assert lig.GetAtomWithIdx(23).GetAtomicNum() == 9
        traces[uid] = np.stack(
            (delta, d[:, :, 23].min(axis=1), vdw[:, :, 23].max(axis=1))
        )
        rows.append(
            dict(
                id=uid,
                rmsd=row["rmsd"],
                fixed=row["mmff1"],
                angle_deg=selected,
                energy=float(row["mmff1"]) + delta[selected],
                change=delta[selected],
                change_5deg=delta[::5].min(),
                receptor_self_change=dself[selected],
                inter_change=inter[selected] - inter[0],
                prior_F_H_distance=d[0, :, 23].min(),
                after_F_H_distance=d[selected, :, 23].min(),
                prior_pair_vdw=vdw[0, :, 23].max(),
                after_pair_vdw=vdw[selected, :, 23].max(),
            )
        )
        if uid == probe:
            # Same joint topology and same coordinates except the three H: any constant
            # omitted ligand torsions cancel, including RDKit's large-graph match cap.
            joint = Chem.CombineMols(rec, lig)
            ff = AllChem.MMFFGetMoleculeForceField(
                joint,
                properties(joint),
                nonBondedThresh=1000,
                ignoreInterfragInteractions=False,
            )
            J = joint.GetConformer().GetPositions()
            start = ff.CalcEnergy(J.ravel().tolist())
            J[hs] = H[selected]
            end = ff.CalcEnergy(J.ravel().tolist())
            checks = dict(
                id=uid,
                angle_deg=selected,
                joint_before=start,
                joint_after=end,
                component_delta=delta[selected],
                error=end - start - delta[selected],
            )
            assert abs(checks["error"]) < 1e-5
    write(out / "poses.csv", rows)
    np.savez_compressed(out / "profiles.npz", protein_self_kcal_mol=dself, **traces)
    save(
        out / "check.json",
        dict(
            **checks,
            receptor_atoms=rec.GetNumAtoms(),
            angles=360,
            protein_component_sizes=list(map(len, Chem.GetMolFrags(rec))),
            receptor_self_forcefield_energy_calls=360,
            joint_forcefield_energy_calls=2,
            cpu_s=time.process_time() - t0[1],
            wall_s=time.monotonic() - t0[0],
            peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        ),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("out", type=Path)
    calculate(**vars(p.parse_args()))
