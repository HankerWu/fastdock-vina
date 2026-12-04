"""Estimate ligand-site dehydration from explicit-water count distributions and a docked pose."""
import argparse
import csv
from dataclasses import dataclass
import json
from pathlib import Path
import sys

import numpy as np
from rdkit import Chem
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist

VDW = dict(C=1.70, N=1.55, O=1.52, S=1.80, P=1.80, F=1.47, Cl=1.75, Br=1.85,
           I=1.98, Mg=1.73, Zn=1.39)
AD_ELEMENTS = {"A": "C", "NA": "N", "OA": "O", "SA": "S", "HD": "H"}
WATER_RADIUS = 1.4
RING_N = Chem.MolFromSmarts("[nH0X2+0]")
AMIDE = Chem.MolFromSmarts("[#6]-[CX3](=[OX1+0])-[NX3H1+0]-[#6]")


def sphere_points(n):
    i = np.arange(n) + 0.5
    z = 1 - 2 * i / n
    # Center the angles so the point set is invariant to a half-turn about x.
    phi = np.pi * (3 - np.sqrt(5)) * (i - n/2)
    r = np.sqrt(1 - z*z)
    return np.column_stack([r*np.cos(phi), r*np.sin(phi), z])


SPHERE = sphere_points(256)


def penalty(probabilities, burial, replacement, rt):
    """Energy in kcal/mol. probabilities[n] is the solvent probability of n partners."""
    return -rt * np.log(np.polynomial.polynomial.polyval(
        1 - burial*(1-replacement), probabilities))


def contact_quality(donor, hydrogen, acceptor):
    dh = donor - hydrogen
    ah = acceptor - hydrogen
    length = np.linalg.norm(dh, axis=-1) * np.linalg.norm(ah, axis=-1)
    cos = np.divide(np.sum(dh*ah, axis=-1), length,
                    out=np.ones_like(length), where=length > 0)
    angle = np.degrees(np.arccos(np.clip(cos, -1, 1)))
    distance = np.linalg.norm(donor-acceptor, axis=-1)
    return np.clip((3.5-distance)/0.5, 0, 1) * np.clip((angle-120)/40, 0, 1)


@dataclass(frozen=True)
class Site:
    kind: str
    atom: int             # zero-based heavy atom in input graph
    frame_atoms: tuple[int, int]
    hydrogen: int | None  # PDBQT serial for an explicit donor H


def ligand_sites(mol, index_map, *, parent_hydrogens=None):
    sites = set()
    for i, in mol.GetSubstructMatches(RING_N):
        neighbors = tuple(a.GetIdx() for a in mol.GetAtomWithIdx(i).GetNeighbors())
        sites.add(Site("ring_N", i, neighbors, None))
    explicit = Chem.AddHs(mol)
    for _, carbonyl, oxygen, nitrogen, other in mol.GetSubstructMatches(AMIDE):
        # Imides are not represented by the secondary amide probe.
        if any(b.GetBondType() == Chem.BondType.DOUBLE and
               b.GetOtherAtomIdx(other) != nitrogen and
               b.GetOtherAtom(explicit.GetAtomWithIdx(other)).GetAtomicNum() == 8
               for b in explicit.GetAtomWithIdx(other).GetBonds()):
            continue
        if parent_hydrogens is None:
            h, = [a.GetIdx() for a in explicit.GetAtomWithIdx(nitrogen).GetNeighbors()
                  if a.GetAtomicNum() == 1]
            hydrogen = index_map[h+1]
        else:
            hydrogen, = parent_hydrogens[nitrogen]
        sites.update([Site("amide_O", oxygen, (carbonyl, nitrogen), None),
                      Site("amide_NH", nitrogen, (carbonyl, other), hydrogen)])
    return sorted(sites, key=lambda s: s.atom)


def atom_rows(text):
    return [l for l in text.splitlines() if l.startswith(("ATOM  ", "HETATM"))]


def coordinates(rows):
    return np.array([[float(l[i:i+8]) for i in (30, 38, 46)] for l in rows])


class Receptor:
    def __init__(self, pdbqt):
        rows = atom_rows(pdbqt)
        xyz = coordinates(rows)
        types = np.array([l.split()[-1] for l in rows])
        elements = np.array([AD_ELEMENTS.get(t, t) for t in types])
        heavy = elements != "H"
        self.xyz = xyz[heavy]
        self.radii = np.array([VDW[e]+WATER_RADIUS for e in elements[heavy]])
        self.tree = cKDTree(self.xyz)
        donors, hydrogens = [], []
        residues = np.array([l[17:27] for l in rows])
        for i in np.flatnonzero(types == "HD"):
            near = np.flatnonzero((residues == residues[i]) & np.isin(elements, ["N", "O", "S"]))
            dist = np.linalg.norm(xyz[near]-xyz[i], axis=1)
            parents = near[(dist >= 0.65) & (dist <= np.where(elements[near] == "S", 1.55, 1.23))]
            if len(parents) != 1:
                raise ValueError(f"Ambiguous hydrogen parent ({len(parents)}) for {rows[i]}")
            donors.append(xyz[parents[0]])
            hydrogens.append(xyz[i])
        self.donors = np.array(donors).reshape(-1, 3)
        self.hydrogens = np.array(hydrogens).reshape(-1, 3)
        self.acceptors = xyz[np.isin(types, ["OA", "NA", "SA"])]
        self.donor_tree = cKDTree(self.donors)
        self.acceptor_tree = cKDTree(self.acceptors)

    def replacement(self, center, h):
        if h is None:
            near = self.donor_tree.query_ball_point(center, 3.5)
            return contact_quality(self.donors[near], self.hydrogens[near], center).max(initial=0)
        near = self.acceptor_tree.query_ball_point(center, 3.5)
        return contact_quality(center, h, self.acceptors[near]).max(initial=0)

    def burial(self, site, ligand, radii):
        atom = site.atom
        center = ligand[atom]
        # The bisector and normal follow the molecule. Reversing the two frame
        # atoms reverses y and z together, a symmetry of the spherical lattice.
        bonds = ligand[list(site.frame_atoms)] - center
        bonds /= np.linalg.norm(bonds, axis=1)[:, None]
        axis = bonds[0] + bonds[1]
        normal = np.cross(bonds[0], bonds[1])
        if np.linalg.norm(normal) < 1e-8:
            raise ValueError(f"Collinear site frame at atom {atom}")
        axis /= np.linalg.norm(axis)
        normal /= np.linalg.norm(normal)
        frame = np.stack([axis, np.cross(normal, axis), normal])
        points = center + radii[atom]*(SPHERE @ frame)
        dist = np.linalg.norm(ligand-center, axis=1)
        near = (dist < radii[atom]+radii) & (np.arange(len(radii)) != atom)
        free = points[~(cdist(points, ligand[near], "sqeuclidean") < radii[near]**2).any(axis=1)]
        if not len(free):
            return 0.
        candidates = self.tree.query_ball_point(center, radii[atom]+self.radii.max())
        occupied = cdist(free, self.xyz[candidates], "sqeuclidean") < self.radii[candidates]**2
        return occupied.any(axis=1).mean()


def prepared_sites(ligand, query_graph, serial_index_pairs):
    mol, serials = query_graph(ligand)
    parent_hydrogens = {}
    for parent, serial in serial_index_pairs(ligand.splitlines(), "REMARK H PARENT"):
        parent_hydrogens.setdefault(parent-1, []).append(serial)
    sites = ligand_sites(mol, {}, parent_hydrogens=parent_hydrogens)
    radii = np.array([VDW[a.GetSymbol()] + WATER_RADIUS for a in mol.GetAtoms()])
    return sites, radii, tuple(serials[i] for i in range(len(radii)))


def site_contacts(receptor, pose, sites, radii, serials):
    rows = atom_rows(pose)
    xyz = dict(zip((int(line[6:11]) for line in rows), coordinates(rows), strict=True))
    ligand = np.array([xyz[serial] for serial in serials])
    for site in sites:
        burial = receptor.burial(site, ligand, radii)
        hydrogen = xyz[site.hydrogen] if site.hydrogen is not None else None
        replacement = receptor.replacement(ligand[site.atom], hydrogen)
        yield site.kind, burial, replacement


def read_histograms(path):
    hist = json.loads(path.read_text())
    for arm, distributions in hist.items():
        for kind in ("ring_N", "amide_O", "amide_NH"):
            p = np.asarray(distributions[kind])
            if (p.ndim != 1 or not len(p) or p[0] <= 0 or (p < 0).any()
                    or not np.isfinite(p).all() or not np.isclose(p.sum(), 1)):
                raise ValueError(f"Expected a normalized water-count histogram with nonzero p0 for {arm}/{kind}")
    if not hist or "transfer" not in hist or "burial_only" in hist:
        raise ValueError("Histograms require a transfer distribution, with burial_only reserved for the diagnostic")
    return hist


def corrected_scores(native, contacts, hist, rt):
    values = {arm: native for arm in (*hist, "burial_only")}
    for kind, f, q in contacts:
        for arm, distribution in hist.items():
            values[arm] += penalty(distribution[kind], f, q, rt)
        values["burial_only"] += penalty(hist["transfer"][kind], f, 0, rt)
    return values


def main():
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
    from make_scaffold_anchors import query_graph
    from score_physical_pool import pdbqt_chemistry_record, serial_index_pairs
    from select_zinc_pose import read_models, read_score_header

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receptor", type=Path, help="rigid prepared receptor PDBQT with its original polar hydrogens")
    parser.add_argument("ligand", type=Path, help="prepared Meeko ligand PDBQT")
    parser.add_argument("pool", type=Path, help="native Vina pose pool in receptor coordinates")
    parser.add_argument("histograms", type=Path, help="JSON mapping arm to site kind to water-count probabilities")
    parser.add_argument("--temperature", type=float, default=298.15, help="temperature in kelvin")
    parser.add_argument("--all-poses", action="store_true", help="score all models in native order for diagnostics")
    args = parser.parse_args()
    if not np.isfinite(args.temperature) or args.temperature <= 0:
        parser.error("Temperature must be positive and finite")

    receptor = Receptor(args.receptor.read_text())
    ligand = args.ligand.read_text()
    identity = pdbqt_chemistry_record(ligand)
    sites, radii, serials = prepared_sites(ligand, query_graph, serial_index_pairs)
    hist = read_histograms(args.histograms)
    rt = 0.00198720425864 * args.temperature
    versions = read_models(args.pool.read_text().splitlines())
    writer = csv.DictWriter(sys.stdout, ["model", "native", "n_sites", *hist, "burial_only"])
    writer.writeheader()
    for model, lines in versions.items():
        if model != 1 and not args.all_poses:
            continue
        text = "\n".join(lines)
        if identity != pdbqt_chemistry_record(text):
            parser.error(f"MODEL {model} and prepared ligand have different indexed chemistry")
        score = read_score_header(model, lines)
        if score["pro_score"] is not None:
            parser.error("This correction requires native Vina pose order")
        native = score["native_score"]
        contacts = site_contacts(receptor, text, sites, radii, serials)
        values = corrected_scores(native, contacts, hist, rt)
        writer.writerow(dict(model=model, native=native, n_sites=len(sites), **values))


if __name__ == "__main__":
    main()
