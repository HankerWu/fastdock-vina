"""Write three search-anchor sites for the Stamford BACE1 iminopyrimidinone series."""

import argparse
import sys
from pathlib import Path

from rdkit import Chem

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
from make_scaffold_anchors import query_graph

# The carbonyl oxygen, terminal amidinium nitrogen and tetrahedral ring carbon
# retain their chemical roles throughout this six-membered-ring series.
RING = Chem.MolFromSmarts("[NH2+]=[C;R]1[NH;R][C;X4;R][CH2;R][C;R](=O)[N;R]1")
SITE_INDICES = (0, 3, 6)


def site_serials(text):
    molecule, serials = query_graph(text)
    matches = molecule.GetSubstructMatches(RING)
    if len(matches) != 1:
        raise ValueError(
            "Expected one protonated iminopyrimidinone ring in the prepared ligand"
        )
    return [serials[matches[0][i]] for i in SITE_INDICES]


def anchor_rows(query, reference):
    query_serials = site_serials(query)
    reference_serials = site_serials(reference)
    positions = {
        int(line[6:11]): tuple(float(line[i : i + 8]) for i in (30, 38, 46))
        for line in reference.splitlines()
        if line.startswith(("ATOM  ", "HETATM"))
    }
    return "".join(
        f"{serial} {x:.3f} {y:.3f} {z:.3f}\n"
        for serial, (x, y, z) in zip(
            query_serials, (positions[s] for s in reference_serials)
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("query", type=Path, help="prepared query ligand PDBQT")
    parser.add_argument(
        "reference",
        type=Path,
        help="single prepared donor pose in receptor coordinates",
    )
    args = parser.parse_args()
    sys.stdout.write(anchor_rows(args.query.read_text(), args.reference.read_text()))
