"""Run the normal Meeko CLI after ignoring one documented, chemically unsupported bond."""

from pathlib import Path
import sys
from meeko import Polymer
from meeko.cli import mk_prepare_receptor

pairs = {"5HK2": ("A:39", "A:153"), "6DK1": ("A:186", "A:199")}
if __name__ == "__main__":
    pdb = Path(sys.argv[sys.argv.index("--read_pdb") + 1]).parent.name
    pair = pairs.get(pdb)
    if pair:
        from_pdb = Polymer.from_pdb_string.__func__

        def from_corrected_pdb(cls, *args, **kwargs):
            assert not kwargs.get("bonds_to_delete")
            return from_pdb(cls, *args, **dict(kwargs, bonds_to_delete=[pair]))

        Polymer.from_pdb_string = classmethod(from_corrected_pdb)
        print("Ignored topology assignment", pdb, pair, flush=True)
    sys.exit(mk_prepare_receptor.main())
