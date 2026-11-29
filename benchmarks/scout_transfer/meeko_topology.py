"""Remove only the four specified noncovalent residue-pair assignments."""

from pathlib import Path
import sys

import meeko.polymer as polymer
from meeko.cli import mk_prepare_receptor

PAIRS = {"4TZ4": [(109, 177), (205, 230)], "8D7V": [(264, 334), (325, 394)]}


if __name__ == "__main__":
    name = Path(sys.argv[sys.argv.index("--read_pdb") + 1]).parent.name
    expected = {frozenset((f"A:{a}", f"A:{b}")) for a, b in PAIRS[name]}
    original = polymer.find_inter_mols_bonds

    def inter_mols(mols):
        bonds = original(mols)
        excluded = {key for key in bonds if frozenset(key) in expected}
        if {frozenset(key) for key in excluded} != expected:
            raise ValueError("Unexpected inferred bond set")
        for pair in sorted(excluded):
            atom_pairs = bonds.pop(pair)
            for indices in atom_pairs:
                print("Excluded inferred bond:", pair, indices, flush=True)
        return bonds

    # Meeko 0.7.1 refuses bonds_to_delete when a residue pair has two inferred
    # links. Apply exactly the registered dictionary deletions before templating.
    polymer.find_inter_mols_bonds = inter_mols
    sys.exit(mk_prepare_receptor.main())
