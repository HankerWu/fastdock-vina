"""Check Meeko's covalent macrocycle encoding and filter archived docking poses."""

import argparse
import json
from math import isfinite
from pathlib import Path
import re

import numpy as np
from rdkit import Chem

from score_physical_pool import (PDBQT_ELEMENT_ALIASES, RECEPTOR_HYDROGEN,
                                 pdbqt_chemistry_record, serial_index_pairs)
from select_zinc_pose import read_models, read_score_header

CLOSURE_TYPE = re.compile(r"(?:CG|G)[0-3]")


def atom_records(lines):
    records = {}
    for line in lines:
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        serial = int(line[6:11])
        position = np.array([float(line[i:i + 8]) for i in (30, 38, 46)])
        if serial <= 0 or serial in records or not np.isfinite(position).all():
            raise ValueError("Each atom needs a unique positive serial and finite coordinates")
        records[serial] = line.split()[-1], position
    return records


def mapped_heavy_graph(lines, atoms):
    """Return the original Meeko graph and its real PDBQT atom indices."""
    [smiles] = [line.removeprefix("REMARK SMILES ") for line in lines
                if line.startswith("REMARK SMILES ") and not line.startswith("REMARK SMILES IDX ")]
    graph = Chem.MolFromSmiles(smiles)
    pairs = serial_index_pairs(lines, "REMARK SMILES IDX ")
    serials = {index - 1: serial for index, serial in pairs}
    actual = {serial: PDBQT_ELEMENT_ALIASES.get(kind, kind.upper())
              for serial, (kind, _) in atoms.items()
              if kind not in RECEPTOR_HYDROGEN
              and not (kind.startswith("G") and CLOSURE_TYPE.fullmatch(kind))}
    if (graph is None or len(Chem.GetMolFrags(graph)) != 1
            or len(serials) != len(pairs) or len(set(serials.values())) != len(pairs)
            or set(serials) != set(range(graph.GetNumAtoms()))
            or {serials[a.GetIdx()]: a.GetSymbol().upper() for a in graph.GetAtoms()} != actual):
        raise ValueError("Meeko SMILES and index records must describe every real heavy atom exactly once")
    return graph, serials


def branch_membership(lines):
    """Recover the rotating subtree described by each PDBQT branch."""
    active = []
    branches = {}
    for line in lines:
        if line.startswith("BRANCH "):
            _, parent, child = line.split()
            axis = (int(parent), int(child))
            branches[axis] = set()
            active.append(axis)
        elif line.startswith("ENDBRANCH "):
            _, parent, child = line.split()
            if not active or active.pop() != (int(parent), int(child)):
                raise ValueError("PDBQT contains unmatched BRANCH and ENDBRANCH records")
        elif line.startswith(("ATOM  ", "HETATM")):
            serial = int(line[6:11])
            for axis in active:
                branches[axis].add(serial)
    if active:
        raise ValueError("PDBQT branch was not closed")
    return branches


def closure_groups(atoms, edges, branches):
    labels = {}
    for serial, (kind, _) in atoms.items():
        if CLOSURE_TYPE.fullmatch(kind):
            labels.setdefault(kind, []).append(serial)
    cuts = {}
    for real_type, ends in labels.items():
        if not real_type.startswith("CG"):
            if "C" + real_type not in labels:
                raise ValueError(f"Closure label {real_type} has no real ends")
            continue
        ghosts = labels.get(real_type[1:], [])
        edge = tuple(sorted(ends))
        if len(ends) != 2 or len(ghosts) != 2 or edge not in edges or not edges[edge].IsInRing():
            raise ValueError(f"{real_type} must identify one original ring bond and two virtual atoms")
        for ordered in (ghosts, ghosts[::-1]):
            paired = zip(ends, ordered, strict=True)
            if all(np.linalg.norm(atoms[a][1] - atoms[b][1]) <= 0.001 for a, b in paired):
                break
        else:
            raise ValueError(f"{real_type} virtual atoms do not match the prepared ring-end positions")
        for anchor, ghost in zip(reversed(ends), ordered, strict=True):
            if any((anchor in members) != (ghost in members) for members in branches.values()):
                raise ValueError(f"{real_type} virtual atom {ghost} does not move with opposite anchor {anchor}")
        cuts[edge] = tuple(ghosts)
    return cuts


def unconstrained_edges(branches, edges, cut_edges):
    """List non-cut edges stretched by rotation of one branch alone."""
    result = []
    for a, b in edges:
        if (a, b) in cut_edges:
            continue
        for axis, descendants in branches.items():
            if (a in descendants) != (b in descendants) and a not in axis and b not in axis:
                result.append({"serials": [a, b], "branch_axis": list(axis)})
                break
    return result


def bond_length(atoms, edge):
    a, b = edge
    return float(np.linalg.norm(atoms[a][1] - atoms[b][1]))


def stereo_mismatches(graph, serials, atoms):
    geometry = Chem.Mol(graph)
    conf = Chem.Conformer(graph.GetNumAtoms())
    for index, serial in serials.items():
        conf.SetAtomPosition(index, atoms[serial][1])
    geometry.AddConformer(conf)
    Chem.RemoveStereochemistry(geometry)
    Chem.AssignStereochemistryFrom3D(geometry)
    centers = dict(Chem.FindMolChiralCenters(geometry, includeUnassigned=True))
    expected_centers = dict(Chem.FindMolChiralCenters(graph))
    bad_centers = [serials[index] for index, tag in expected_centers.items() if centers.get(index) != tag]
    bad_double_bonds = []
    for bond in graph.GetBonds():
        if (bond.GetBondType() == Chem.BondType.DOUBLE and bond.GetStereo() != Chem.BondStereo.STEREONONE
                and bond.GetStereo() != geometry.GetBondWithIdx(bond.GetIdx()).GetStereo()):
            bad_double_bonds.append([serials[bond.GetBeginAtomIdx()], serials[bond.GetEndAtomIdx()]])
    return bad_centers, bad_double_bonds


def check_macrocycle(ligand, pool=None, tolerance=0.2):
    """Compare an optional pose pool with the indexed chemical graph and input bond lengths."""
    lines = ligand.splitlines()
    atoms = atom_records(lines)
    graph, serials = mapped_heavy_graph(lines, atoms)
    edges = {tuple(sorted((serials[b.GetBeginAtomIdx()], serials[b.GetEndAtomIdx()]))): b for b in graph.GetBonds()}
    branches = branch_membership(lines)
    cuts = closure_groups(atoms, edges, branches)
    free = unconstrained_edges(branches, edges, cuts)
    bad_centers, bad_double_bonds = stereo_mismatches(graph, serials, atoms)
    usable = not (free or bad_centers or bad_double_bonds)
    result = dict(valid_input=usable, heavy_atoms=graph.GetNumAtoms(),
                  closure_bonds=[list(edge) for edge in cuts], unconstrained_bonds=free,
                  invalid_tetrahedral_centers=bad_centers, invalid_double_bonds=bad_double_bonds)
    if pool is None:
        return result

    initial_lengths = {edge: bond_length(atoms, edge) for edge in edges}
    chemistry = pdbqt_chemistry_record(ligand)
    poses = []
    for model, body in read_models(pool.splitlines()).items():
        if pdbqt_chemistry_record("\n".join(body)) != chemistry:
            raise ValueError(f"Model {model} differs from the prepared PDBQT outside coordinates")
        placed = atom_records(body)
        header = read_score_header(model, body)
        changed = []
        for edge, ref in initial_lengths.items():
            actual = bond_length(placed, edge)
            if abs(actual - ref) > tolerance:
                changed.append(dict(serials=list(edge), closure=edge in cuts, input_A=ref, pose_A=actual))
        bad_centers, bad_double_bonds = stereo_mismatches(graph, serials, placed)
        poses.append(dict(model=model, native_rank=header["native_rank"], native_score=header["native_score"],
                          geometry_valid=not (changed or bad_centers or bad_double_bonds),
                          bond_violations=changed, invalid_tetrahedral_centers=bad_centers,
                          invalid_double_bonds=bad_double_bonds))
    if not poses:
        raise ValueError("Expected at least one complete native pose")
    eligible = [pose for pose in poses if pose["geometry_valid"]]
    selected = min(eligible, key=lambda pose: pose["native_rank"]) if usable and eligible else None
    return result | dict(bond_tolerance_A=tolerance, poses=poses,
                         first_valid_native_pose=selected)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ligand", type=Path, help="Meeko ligand PDBQT before docking")
    parser.add_argument("--poses", type=Path, help="Native PDBQT pose pool from the same ligand input")
    parser.add_argument("--bond-tolerance", type=float, default=0.2,
                        help="Maximum change in a true heavy-atom bond length in Å")
    args = parser.parse_args()
    if not isfinite(args.bond_tolerance) or args.bond_tolerance <= 0:
        parser.error("--bond-tolerance must be a finite positive length")
    try:
        report = check_macrocycle(args.ligand.read_text(), args.poses.read_text() if args.poses else None,
                                  args.bond_tolerance)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    print(json.dumps(report, indent=2, allow_nan=False))
    return 0 if report["valid_input"] and (not args.poses or report["first_valid_native_pose"]) else 2


if __name__ == "__main__":
    raise SystemExit(main())
