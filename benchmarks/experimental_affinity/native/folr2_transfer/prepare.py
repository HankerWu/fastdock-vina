"""Apply the existing Diverse100 receptor preparation and lock the 4KMZ holo site."""
import argparse
import hashlib
import importlib.metadata
import json
from pathlib import Path
import sys

import numpy as np

PDB_SHA = "c14ce2237864c47f2049f60d15d9cb070d376155f3e1d07ed16a5126daa0b1e8"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("repo", "pdb", "inputs", "receipt"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    sys.path.insert(0, str(args.repo.resolve() / "benchmarks/diverse100"))
    # The existing Diverse100 module shares this script's filename.
    import importlib.util
    path = args.repo / "benchmarks/diverse100/prepare.py"
    spec = importlib.util.spec_from_file_location("diverse100_prepare", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    if hashlib.sha256(args.pdb.read_bytes()).hexdigest() != PDB_SHA:
        raise ValueError("Unexpected 4KMZ deposition")
    lines = args.pdb.read_text().splitlines()
    refs, atoms = mod.pick_components(lines, "A")
    ligand = next(ls for _, key, ls in refs if key == "FOL A 301 ")
    rigid, meta = mod.protein(ligand, atoms, lines, dict(chain="A"))
    args.inputs.mkdir(parents=True, exist_ok=True)
    receptor = args.inputs / "4KMZ-receptor.pdbqt"
    receptor.write_text(rigid)
    center = np.mean([mod.xyz(l) for l in ligand], axis=0)
    info = {k: meta[k] for k in ("retained_chains", "waters_within_3p5", "metal", "contact_residues")}
    info.update(pdb="4KMZ", pdb_sha256=PDB_SHA, known_site="FOL A 301", reference_heavy_atoms=len(ligand),
                center=[round(float(v), 6) for v in center], size=[26, 26, 26], receptor_sha256=mod.sha(receptor),
                prepare_module_sha256=mod.sha(path), meeko=importlib.metadata.version("meeko"),
                rdkit=importlib.metadata.version("rdkit"))
    args.receipt.write_text(json.dumps(info, indent=2) + "\n")


if __name__ == "__main__":
    main()
