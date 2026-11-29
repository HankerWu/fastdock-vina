"""Check exact scaffold independence against the prepared longitudinal comparison panels."""

import argparse
import csv
import hashlib
import io
import json
import tarfile
from pathlib import Path
from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BENCH = ROOT / "benchmarks"
GEOM = BENCH / "geometry_comparison/upstream/four_versions/inputs.json"
fp = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


def molecule(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(smiles)
    scaffold = MurckoScaffold.GetScaffoldForMol(mol)
    return Chem.MolToSmiles(scaffold, isomericSmiles=False), fp.GetFingerprint(mol)


def structures(archive):
    entries = []
    with tarfile.open(archive) as arc:
        for m in arc.getmembers():
            if Path(m.name).name != "ligand.pdbqt" or not m.isfile():
                continue
            data = arc.extractfile(m).read()
            smiles = next(
                l
                for l in data.decode().splitlines()
                if l.startswith("REMARK SMILES ")
                and not l.startswith("REMARK SMILES IDX ")
            ).split()[2]
            identity = Path(m.name).parent.name
            entries.append(
                (identity, smiles, hashlib.sha256(data).hexdigest(), archive.name)
            )
    return entries


def render(archive, additional_archives=(), expected_ids=("2RH1", "3D4S", "3HL5")):
    g = json.loads(GEOM.read_text())
    baseline = []
    for a in [
        ROOT / g["archive"],
        ROOT / g["cognate"]["archive"],
        BENCH / "stage_local_structure/external/inputs.tar.xz",
        BENCH / "search_trial_nov28/external_inputs.tar.xz",
        BENCH / "fork_structure/external/inputs.tar.xz",
        BENCH / "gate_round/holdout/inputs.tar.xz",
        BENCH / "rebaseline_validation/external/inputs.tar.xz",
        BENCH / "cumulative/external/inputs.tar.xz",
        *additional_archives,
    ]:
        baseline.extend(structures(a))
    path = BENCH / "geometry_comparison/affinity/panel.csv"
    with path.open() as h:
        for r in csv.DictReader(h):
            baseline.append(
                (r["compound"], r["smiles"], "", str(path.relative_to(ROOT)))
            )
    bank = [(*r, *molecule(r[1])) for r in baseline]
    prospective = structures(archive)
    assert {r[0] for r in prospective} == set(expected_ids)
    rows = []
    for pid, smiles, dig, _ in prospective:
        scaffold, finger = molecule(smiles)
        overlap = sorted({r[0] for r in bank if r[4] == scaffold})
        sim, nearest = max(
            (DataStructs.TanimotoSimilarity(finger, r[5]), r[0]) for r in bank
        )
        rows.append(
            dict(
                pdb=pid,
                input_sha256=dig,
                smiles=smiles,
                murcko_no_stereo=scaffold,
                matching_historical_ids="|".join(overlap),
                unique_historical_scaffolds=len({r[4] for r in bank}),
                max_morgan_r2_tanimoto=sim,
                nearest_historical_id=nearest,
                rdkit=rdBase.rdkitVersion,
            )
        )
    return sorted(rows, key=lambda r: r["pdb"])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    p.add_argument(
        "--archive",
        type=Path,
        default=BENCH / "transition_validation/external/inputs.tar.xz",
    )
    a = p.parse_args()
    rows = render(a.archive.resolve())
    stream = io.StringIO()
    w = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    path = HERE / "scaffolds.csv"
    if a.write:
        path.write_text(stream.getvalue())
    else:
        assert path.read_text() == stream.getvalue()
    print(stream.getvalue(), end="")
