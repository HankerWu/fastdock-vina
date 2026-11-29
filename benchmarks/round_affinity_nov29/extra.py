"""Prepare and run the previously capped BACE1 same-assay analogue set."""

import argparse
import csv
import json
import os
from pathlib import Path
import sys
import time

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
sys.path.insert(0, str(BENCH / "cumulative/affinity"))
import run

SERIES = "CHEMBL2155063"
RECEPTORS = run.STATES["BACE1"]


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def prepare(work):
    from rdkit import Chem, rdBase
    from rdkit.Chem.Scaffolds import MurckoScaffold
    import meeko

    sys.path.insert(0, str(BENCH / "kinase_state_affinity/source"))
    from prepare import ligand

    wall = time.perf_counter()
    cpu = time.process_time()
    work.mkdir(parents=True, exist_ok=True)
    run.prepare(work)
    ids = {
        r["compound"]
        for r in rows(run.SOURCE / "exclusions.csv")
        if r["assay"] == SERIES and r["reason"] == "beyond first eight eligible IDs"
    }
    assert len(ids) == 6
    original = json.loads((work / "raw/CHEMBL2150878_Ki.json").read_text())
    assay = [
        r
        for r in original["activities"]
        if r["assay_chembl_id"] == SERIES and r["molecule_chembl_id"] in ids
    ]
    assert len(assay) == len(ids) == len({r["molecule_chembl_id"] for r in assay})
    panel = []
    for r in sorted(assay, key=lambda a: a["molecule_chembl_id"]):
        assert (
            r["standard_type"],
            r["standard_units"],
            r["standard_relation"],
            r["target_organism"],
        ) == ("Ki", "nM", "=", "Homo sapiens")
        cid = r["molecule_chembl_id"]
        mol = Chem.MolFromSmiles(r["canonical_smiles"])
        # All six have the same exocyclic, terminal imino nitrogen. Apply the
        # historical fixed microstate before deriving exact scaffold and pose input.
        (match,) = mol.GetSubstructMatches(Chem.MolFromSmarts("[NH1;D1;!R;+0]=C(N)N"))
        atom = mol.GetAtomWithIdx(match[0])
        atom.SetFormalCharge(1)
        atom.SetNumExplicitHs(2)
        atom.SetNoImplicit(True)
        Chem.SanitizeMol(mol)
        assert not any(
            s.specified == Chem.StereoSpecified.Unspecified for s in Chem.FindPotentialStereo(mol)
        )
        smi = Chem.MolToSmiles(mol)
        ligand(work, {"cid": cid, "smiles": smi})
        path = work / "prepared" / (cid + ".pdbqt")
        panel.append(
            dict(
                target="BACE1",
                assay=SERIES,
                endpoint="Ki",
                compound=cid,
                name=cid,
                value_nM=r["standard_value"],
                source_smiles=r["canonical_smiles"],
                smiles=smi,
                formal_charge=Chem.GetFormalCharge(mol),
                scaffold=MurckoScaffold.MurckoScaffoldSmiles(mol=mol),
                pdbqt_sha256=run.digest(path),
            )
        )
    with (work / "panel.csv").open("w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=panel[0])
        w.writeheader()
        w.writerows(panel)
    import resource

    meta = dict(
        rdkit=rdBase.rdkitVersion,
        meeko=meeko.__version__,
        cpu_s=time.process_time() - cpu,
        wall_s=time.perf_counter() - wall,
        peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        extracted_source_archive_sha256=run.ASSET,
    )
    (work / "preparation.json").write_text(json.dumps(meta, indent=2) + "\n")


def cells(work):
    for seed in run.SEEDS:
        for row in rows(work / "panel.csv"):
            for receptor in RECEPTORS:
                yield receptor, row, seed


def dock(work, arm, binary):
    binary = binary.resolve(strict=True)
    os.chdir(work)
    (work / "outputs" / arm / "nominal").mkdir(parents=True, exist_ok=True)
    sha = run.digest(binary)
    for job in cells(work):
        run.run_cell(job, arm, binary, "nominal", 12000, sha)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    p = sub.add_parser("prepare")
    p.add_argument("work", type=Path)
    p = sub.add_parser("run")
    p.add_argument("work", type=Path)
    p.add_argument("arm", choices=run.ENGINES)
    p.add_argument("binary", type=Path)
    args = parser.parse_args()
    work = args.work.resolve()
    if args.action == "prepare":
        prepare(work)
    else:
        dock(work, args.arm, args.binary)
