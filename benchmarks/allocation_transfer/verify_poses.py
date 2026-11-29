"""Independent deposited-coordinate and CCD verification, normalized through UniProt residue indices."""

from pathlib import Path
import json
import sys
from unittest.mock import patch
from transfer_panel import external_panel, BENCH

sys.path.insert(0, str(BENCH / "search_trial_nov28"))
import verify_external


def verify(family, fixtures, raw):
    source = verify_external.reference

    def reference(work, pdb, component, chain):
        # Independent gemmi/CCD parse; offset is re-read from unmodified deposition.
        ca, center, mol = source(work, pdb, component, chain)
        segs = [
            l
            for l in (work / "raw" / (pdb + ".pdb")).read_text().splitlines()
            if l.startswith("DBREF ")
            and l[12] == chain
            and l[33:39].strip() == external_panel.ACCESSIONS[family]
        ]
        offsets = {int(l[55:60]) - int(l[14:18]) for l in segs} | {
            int(l[62:67]) - int(l[20:24]) for l in segs
        }
        assert len(offsets) == 1
        delta = offsets.pop()
        return {(k + delta, i, r): v for (k, i, r), v in ca.items()}, center, mol

    with patch.object(verify_external, "reference", reference):
        return verify_external.check(fixtures, raw)


if __name__ == "__main__":
    print(
        json.dumps(verify(sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3])), indent=2)
    )
