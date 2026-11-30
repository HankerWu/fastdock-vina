"""Fit each receptor on common Cα coordinates, then compare its aromatic ring to 181L."""
import argparse
import gzip
import hashlib
import json
import urllib.request
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
RING = {
    "181L": ("BNZ", "C1 C2 C3 C4 C5 C6"),
    "4W52": ("BNZ", "C1 C2 C3 C4 C5 C6"),
    "4W53": ("MBN", "C1 C2 C3 C4 C5 C6"),
    "4W54": ("PYJ", "CG CD1 CE1 CZ CE2 CD2"),
    "4W55": ("3H0", "CAI CAE CAC CAB CAD CAF"),
    "4W57": ("N4B", "C1 C2 C3 C4 C5 C6"),
}


def atoms(path, resname=None, atom=None, alt="A"):
    rows = []
    for ln in path.read_text().splitlines():
        if (ln[:6].strip() != ("HETATM" if resname else "ATOM") or ln[21] != "A"
            or ln[16] not in {" ", alt} or resname and ln[17:20] != resname
            or atom and ln[12:16].strip() != atom):
            continue
        rows.append((int(ln[22:26]), ln[17:20], ln[12:16].strip(),
                     [float(ln[a:a+8]) for a in (30,38,46)], float(ln[54:60])))
    return rows


def main(cache):
    sources = json.loads((HERE / "sources.json").read_text())
    cache.mkdir(exist_ok=True)
    for pdb in RING:
        path = cache / (pdb + ".pdb")
        source = sources[path.name]
        if not path.exists():
            frozen = HERE / "inputs" / "depositions" / (path.name + ".gz")
            if frozen.is_file():
                path.write_bytes(gzip.decompress(frozen.read_bytes()))
            else:
                path.write_bytes(urllib.request.urlopen(source["url"], timeout=30).read())
        if hashlib.sha256(path.read_bytes()).hexdigest() != source["sha256"]:
            raise ValueError(path)
    result = {}
    rca = {(i, name): pos for i, name, _, pos, _ in atoms(cache / "181L.pdb", atom="CA")}
    ref = np.array([r[3] for r in atoms(cache / "181L.pdb", resname="BNZ")])
    for pdb, (residue, ring) in RING.items():
        path = cache / (pdb + ".pdb")
        ca = {(i, name): pos for i, name, _, pos, _ in atoms(path, atom="CA")}
        common = sorted(ca.keys() & rca.keys())
        moving, fixed = [np.array([block[k] for k in common]) for block in (ca, rca)]
        x, y = moving - moving.mean(0), fixed - fixed.mean(0)
        u, _, v = np.linalg.svd(x.T @ y)
        u[:,-1] *= np.linalg.det(u @ v)
        rotate = u @ v
        meta = {"matched_CA": len(common), "CA_rmsd_angstrom": float(np.sqrt(np.mean(np.sum((x @ rotate-y)**2,axis=1)))), "poses": {}}
        for alt in ("A", "B"):
            rows = atoms(path, resname=residue, alt=alt)
            if not rows or alt == "B" and rows == atoms(path, resname=residue, alt="A"):
                continue
            by_name = {r[2]: r[3] for r in rows}
            xyz = (np.array([by_name[k] for k in ring.split()]) - moving.mean(0)) @ rotate + fixed.mean(0)
            rr = min(np.sqrt(np.mean(np.sum((np.roll(c, i, axis=0)-ref)**2,axis=1)))
                     for c in (xyz, xyz[::-1]) for i in range(6))
            meta["poses"][alt] = {"ring_rmsd_angstrom": float(rr),
                                  "carbon_occupancies": sorted({r[4] for r in rows})}
        if pdb == "4W53":
            # Compare the frozen methyl orientation as well as the six shared ring atoms.
            from rdkit import Chem
            ligands = list(Chem.SDMolSupplier(str(HERE / "inputs/showcase.sdf"), removeHs=False))
            toluene = next(mol for mol in ligands if mol.GetProp("_Name") == "toluene")
            conf = toluene.GetConformer().GetPositions()
            methyl, = [a for a in toluene.GetAtoms() if a.GetAtomicNum() == 6 and not a.GetIsAromatic()]
            ipso, = [a for a in methyl.GetNeighbors() if a.GetAtomicNum() == 6]
            ring_indices, = toluene.GetRingInfo().AtomRings()
            ring_indices = list(ring_indices)
            k = ring_indices.index(ipso.GetIdx())
            ring_indices = ring_indices[k:] + ring_indices[:k]
            exp = (np.array([by_name[k] for k in ["C", *ring.split()]]) - moving.mean(0)) @ rotate + fixed.mean(0)
            permutations = [ring_indices, [ring_indices[0], *ring_indices[:0:-1]]]
            meta["frozen_toluene_heavy_atom_rmsd_angstrom"] = float(min(
                np.sqrt(np.mean(np.sum((conf[[methyl.GetIdx(), *idx]] - exp)**2, axis=1)))
                for idx in permutations))
        result[pdb] = meta
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    main(parser.parse_args().cache)
