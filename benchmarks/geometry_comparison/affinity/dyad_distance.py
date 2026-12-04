"""Score frozen poses of BACE1 ring amidinium ligands by two Asp contacts."""

import argparse
import csv
import math
from pathlib import Path
import sys

from rdkit import Chem

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
from make_scaffold_anchors import query_graph
from score_physical_pool import pdbqt_chemistry_record
from select_zinc_pose import read_models, read_score_header

HEAD = Chem.MolFromSmarts("[N;H2;+1]=[C;R]([N;H1;R])[N;H0;R]")


def xyz(line):
    return tuple(float(line[i:i+8]) for i in (30, 38, 46))


def acceptors(receptor, chain, residues):
    sites = []
    for residue in residues:
        oxygens = {line[12:16].strip(): xyz(line) for line in receptor.splitlines()
                   if line.startswith(("ATOM  ", "HETATM")) and line[17:20] == "ASP"
                   and line[21] == chain and line[22:26].strip() == str(residue)
                   and line[12:16].strip() in ("OD1", "OD2")}
        if set(oxygens) != {"OD1", "OD2"}:
            raise ValueError(f"Expected both Asp oxygens on {chain}:{residue}")
        sites.append(tuple(oxygens.values()))
    return sites


def score_pool(receptor, ligand, pool, chain, residues):
    graph, serials = query_graph(ligand)
    matches = graph.GetSubstructMatches(HEAD)
    if len(matches) != 1:
        raise ValueError("Expected one ring amidinium donor motif in the prepared ligand")
    donors = {serials[matches[0][i]] for i in (0, 2)}
    identity = pdbqt_chemistry_record(ligand)
    sites = acceptors(receptor, chain, residues)
    for model, lines in read_models(pool.splitlines()).items():
        if identity != pdbqt_chemistry_record("\n".join(lines)):
            raise ValueError(f"MODEL {model} and prepared ligand have different indexed chemistry")
        score = read_score_header(model, lines)
        if score["pro_score"] is not None:
            raise ValueError("This correction requires a native Vina pose pool")
        positions = [xyz(line) for line in lines if line.startswith(("ATOM  ", "HETATM"))
                     and int(line[6:11]) in donors]
        distances = [min(math.dist(o, donor) for o in asp for donor in positions) for asp in sites]
        penalty = sum(-math.expm1(-0.5 * max(d - 3.5, 0) ** 2) for d in distances)
        native = score["native_score"]
        yield dict(rank=model, native=native, corrected=native+penalty,
                   asp1_A=distances[0], asp2_A=distances[1], penalty=penalty)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receptor", type=Path)
    parser.add_argument("ligand", type=Path, help="prepared Meeko ligand PDBQT")
    parser.add_argument("pool", type=Path, help="native Vina pose pool in receptor coordinates")
    parser.add_argument("--chain", default="A")
    parser.add_argument("--asp", type=int, nargs=2, required=True, help="the two Asp residue numbers in the PDBQT")
    args = parser.parse_args()
    if len(args.chain) != 1 or args.asp[0] == args.asp[1]:
        parser.error("Use one chain identifier and two different Asp residue numbers")
    try:
        rows = list(score_pool(args.receptor.read_text(), args.ligand.read_text(),
                               args.pool.read_text(), args.chain, args.asp))
    except (OSError, ValueError) as error:
        parser.error(str(error))
    if not rows:
        parser.error("Expected at least one pose")
    writer = csv.DictWriter(sys.stdout, rows[0])
    writer.writeheader()
    writer.writerows(rows)


if __name__ == "__main__":
    main()
