"""Annotate a Meeko single-ligand PDBQT with exact heavy-atom permutations for Late pose selection."""

import argparse
from collections import defaultdict
from pathlib import Path

from rdkit import Chem


MAX_MATCHES = 1024
HYDROGEN = {"H", "HD", "HS"}
ELEMENT_ALIASES = {"A": "C", "NA": "N", "OA": "O", "SA": "S"}


def remark_pairs(lines, prefix):
    tokens = [v for line in lines if line.startswith(prefix) for v in line[len(prefix):].split()]
    if len(tokens) % 2 or any(not v.isascii() or not v.isdecimal() or int(v) < 1 for v in tokens):
        raise ValueError(f"Invalid positive 1-based index pairs in {prefix.strip()}")
    indices = map(int, tokens)
    return list(zip(indices, indices, strict=True))


def prepared_graph(text, *, allow_macrocycle=False):
    lines = text.splitlines()
    if any(line.startswith(("MODEL ", "ENDMDL")) for line in lines):
        raise ValueError("Expected one unwrapped prepared ligand")
    smiles = [line[len("REMARK SMILES "):] for line in lines
              if line.startswith("REMARK SMILES ") and not line.startswith("REMARK SMILES IDX ")]
    if len(smiles) != 1 or not smiles[0]:
        raise ValueError("Expected one REMARK SMILES record")
    parser = Chem.SmilesParserParams()
    parser.removeHs = False
    parser.parseName = False
    mol = Chem.MolFromSmiles(smiles[0], parser)
    if mol is None or len(Chem.GetMolFrags(mol)) != 1:
        raise ValueError("Prepared SMILES must encode one connected molecule")

    types = {}
    for line in lines:
        if line.startswith(("ATOM  ", "HETATM")):
            serial = int(line[6:11])
            atom_type = line[77:].strip()
            if serial < 1 or serial in types or not atom_type or len(atom_type.split()) != 1:
                raise ValueError("Prepared PDBQT requires unique atom serials and explicit AD types")
            if allow_macrocycle:
                # Meeko closure points are virtual. The paired CG sites are real carbons.
                if atom_type in {"G0", "G1", "G2", "G3"}:
                    continue
                if atom_type in {"CG0", "CG1", "CG2", "CG3"}:
                    atom_type = "C"
            if atom_type == "W" or atom_type.startswith(("G", "CG")) and atom_type[-1].isdigit():
                raise ValueError("Macrocycle closure and virtual sites are unsupported")
            types[serial] = atom_type

    pairs = remark_pairs(lines, "REMARK SMILES IDX ")
    serial_by_index = {index - 1: serial for index, serial in pairs}
    if (len(serial_by_index) != len(pairs) or len(set(serial_by_index.values())) != len(pairs)
            or set(serial_by_index) != set(range(mol.GetNumAtoms()))):
        raise ValueError("REMARK SMILES IDX must map all encoded atoms one-to-one")

    accounted = set(serial_by_index.values())
    extra_hd = defaultdict(list)
    for atom in mol.GetAtoms():
        i = atom.GetIdx()
        serial = serial_by_index[i]
        atom_type = types.get(serial)
        element = ("H" if atom_type in HYDROGEN else ELEMENT_ALIASES.get(atom_type, atom_type))
        if atom.GetAtomicNum() < 1 or element is None or element.upper() != atom.GetSymbol().upper():
            raise ValueError(f"Unrecognized or mismatched explicit AD type at serial {serial}")
    for parent, serial in remark_pairs(lines, "REMARK H PARENT"):
        i = parent - 1
        if i not in serial_by_index or serial in accounted or types.get(serial) not in HYDROGEN:
            raise ValueError(f"Invalid Meeko hydrogen parent at PDBQT serial {serial}")
        atom = mol.GetAtomWithIdx(i)
        if atom.GetAtomicNum() == 1 or len(extra_hd[i]) >= atom.GetTotalNumHs():
            raise ValueError(f"SMILES cannot justify hydrogen parent at index {parent}")
        extra_hd[i].append(types[serial])
        accounted.add(serial)
    if accounted != types.keys():
        raise ValueError("Meeko remarks must account for every prepared atom")

    index_by_serial = {serial: i for i, serial in serial_by_index.items()}
    heavy_indices = [index_by_serial[s] for s, t in types.items() if t not in HYDROGEN]
    if not heavy_indices:
        raise ValueError("Prepared ligand has no heavy atoms")
    fingerprints = []
    for atom in mol.GetAtoms():
        i = atom.GetIdx()
        fingerprints.append((types[serial_by_index[i]], atom.GetAtomicNum(), atom.GetIsotope(),
                             atom.GetFormalCharge(), atom.GetNumRadicalElectrons(),
                             atom.GetTotalNumHs(includeNeighbors=True), atom.GetIsAromatic(),
                             tuple(sorted(extra_hd[i]))))
    return mol, heavy_indices, fingerprints


def permutations(text):
    mol, heavy_indices, fingerprints = prepared_graph(text)
    params = Chem.SubstructMatchParameters()
    params.useChirality = True
    params.useEnhancedStereo = True
    params.uniquify = False
    params.maxMatches = MAX_MATCHES + 1
    matches = mol.GetSubstructMatches(mol, params)
    if len(matches) > MAX_MATCHES:
        raise ValueError(f"Exact graph enumeration exceeds {MAX_MATCHES}; refusing a truncated set")

    heavy_index_by_mol = {index: i for i, index in enumerate(heavy_indices)}
    output = set()
    for match in matches:
        if any(fingerprints[i] != fingerprints[j] for i, j in enumerate(match)):
            continue
        if any((mapped := mol.GetBondBetweenAtoms(match[bond.GetBeginAtomIdx()],
                                                 match[bond.GetEndAtomIdx()])) is None
               or mapped.GetBondType() != bond.GetBondType()
               or mapped.GetIsAromatic() != bond.GetIsAromatic() for bond in mol.GetBonds()):
            continue
        output.add(tuple(heavy_index_by_mol[match[i]] for i in heavy_indices))
    identity = tuple(range(len(heavy_indices)))
    if identity not in output:
        raise ValueError("Molecular self-matches omitted the identity")
    return [identity, *sorted(output - {identity})]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ligand", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    try:
        text = args.ligand.read_text()
        rows = permutations(text)
        prefix = "REMARK FASTDOCK SYMMETRY "
        # Re-preparation replaces the previous annotations.
        original = "".join(line for line in text.splitlines(keepends=True) if not line.startswith(prefix))
        remarks = "".join(prefix + " ".join(map(str, row)) + "\n" for row in rows)
        args.output.write_text(remarks + original)
    except (OSError, ValueError) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
