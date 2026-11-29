"""Prepare annotated ligand-free receiver structures using paired experimental holo sites."""

import argparse
import gzip
import json
import re
from difflib import SequenceMatcher
from pathlib import Path

import gemmi
import numpy as np
from prepare import AA, protein, sha, xyz
from scipy.spatial import cKDTree

ALLOWED_COMPONENTS = set(
    "HOH DOD NA CL MG CA ZN MN K SO4 PO4 GOL EDO NAG FUC MAN NDG BMA".split()
)
APO_TITLE = re.compile(r"\b(?:APO|UNLIGANDED|LIGAND[- ]FREE)\b")


def ca(lines, chain):
    residues = [
        (l[22:27].strip(), l[17:20], xyz(l))
        for l in lines
        if l.startswith("ATOM")
        and l[12:16].strip() == "CA"
        and l[21] == chain
        and l[16] in " A"
        and l[17:20] in AA
    ]
    if len({r[0] for r in residues}) != len(residues):
        raise ValueError("duplicate chain residue")
    return residues


def transform(source, receiver, ref):
    def seq(rr):
        return "".join(gemmi.find_tabulated_residue(r[1]).one_letter_code for r in rr)

    matched = SequenceMatcher(
        None, seq(source), seq(receiver), autojunk=False
    ).get_matching_blocks()
    pairs = {i + k: j + k for i, j, n in matched for k in range(n)}
    fraction = len(pairs) / max(1, min(len(source), len(receiver)))
    if fraction < 0.90:
        raise ValueError("insufficient exact aligned residues in shorter chain")
    q = np.array([r[2] for r in source])
    p = np.array([r[2] for r in receiver])
    close = np.nonzero(cKDTree(ref).query(q)[0] <= 12)[0].tolist()
    use = [i for i in close if i in pairs]
    if len(use) < 12 or len(use) < 0.90 * len(close):
        raise ValueError("incomplete mapped holo pocket")
    x = q[use]
    y = p[[pairs[i] for i in use]]
    a = x.mean(0)
    b = y.mean(0)
    u, _, vt = np.linalg.svd((x - a).T @ (y - b))
    rot = u @ np.diag([1.0, 1.0, np.linalg.det(u @ vt)]) @ vt
    rms = float(np.sqrt(np.mean(np.sum(((x - a) @ rot + b - y) ** 2, axis=1))))
    if rms > 2.5:
        raise ValueError("pocket CA RMSD >2.5 A")
    return (
        rot,
        b - a @ rot,
        dict(
            aligned_ca=len(use),
            pocket_ca=len(close),
            pocket_rmsd=rms,
            exact_shorter_chain_fraction=fraction,
            matched_residues=[[source[i][0], receiver[pairs[i]][0]] for i in use],
        ),
    )


def prepare_candidate(ap, meta, src, out, cache):
    def read(pdb):
        return (
            gzip.decompress((cache / (pdb + ".pdb.gz")).read_bytes())
            .decode()
            .splitlines()
        )

    lines = read(ap["pdb"])
    title = " ".join(l[10:].strip() for l in lines if l.startswith("TITLE"))
    if (
        not APO_TITLE.search(title)
        or "MUTANT" in title
        or any(l.startswith("MODEL") for l in lines)
    ):
        raise ValueError("title/model exclusion")
    if any(
        l.startswith("SEQADV") and l[16] == ap["chain"] and "ENGINEERED MUTATION" in l
        for l in lines
    ):
        raise ValueError("engineered receiver mutation")
    het = {l[17:20].strip() for l in lines if l.startswith("HETATM")}
    if het - ALLOWED_COMPONENTS:
        raise ValueError("unapproved receiver heterocomponent")
    native = json.loads((src / "reference.json").read_text())
    refs = np.asarray(native["references"])
    rot, shift, alignment = transform(
        ca(read(meta["pdb"]), meta["chain"]), ca(lines, ap["chain"]), refs[0]
    )
    projected = refs @ rot + shift
    dummy = [
        f"HETATM{j:5d}  C   QQQ Z9999    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           C"
        for j, (x, y, z) in enumerate(projected[0], 1)
    ]
    atoms = [
        l
        for l in lines
        if l.startswith(("ATOM  ", "HETATM")) and l[76:78].strip() not in {"H", "D"}
    ]
    rigid, details = protein(dummy, atoms, lines, ap)
    tag = f"{meta['pdb']}_to_{ap['pdb']}"
    rel = Path("apo") / meta["target"] / tag
    folder = out / rel
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "receptor.pdbqt").write_text(rigid)
    (folder / "reference.json").write_text(
        json.dumps(
            dict(serials=native["serials"], references=projected.tolist()),
            separators=(",", ":"),
        )
        + "\n"
    )
    center = projected[0].mean(0)
    record = dict(
        target=meta["target"],
        uniprot=meta["uniprot"],
        query=meta["pdb"],
        receiver=ap["pdb"],
        receiver_chain=ap["chain"],
        receiver_resolution=ap["resolution"],
        title=title,
        heterocomponents=sorted(het),
        **alignment,
        transform_rotation=rot.tolist(),
        transform_translation=shift.tolist(),
        center=center.tolist(),
        source_sha256=sha(cache / (ap["pdb"] + ".pdb.gz")),
        receptor=str(rel / "receptor.pdbqt"),
        reference=str(rel / "reference.json"),
        ligand=str(src.relative_to(out) / "ligand.pdbqt"),
    )
    record["receiver_waters_3p5A"] = details["waters_within_3p5"]
    record["receiver_metals"] = details["metal"]
    (folder / "alignment.json").write_text(json.dumps(record, indent=2) + "\n")
    return record


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("candidates", "cache", "data", "output"):
        p.add_argument("--" + k, type=Path, required=True)
    a = p.parse_args()
    a.output.mkdir(parents=True, exist_ok=True)
    all_candidates = json.loads(a.candidates.read_text())
    accepted = []
    fail = []
    # Screening of deposited titles never consults any engine output.
    for r in all_candidates:
        raw = a.cache / (r["pdb"] + ".pdb.gz")
        if not raw.is_file():
            continue
        with gzip.open(raw, "rt") as f:
            title = []
            for line in f:
                if line.startswith("TITLE"):
                    title.append(line[10:].strip())
                if line.startswith(("COMPND", "SOURCE", "ATOM ")):
                    break
        if APO_TITLE.search(" ".join(title)):
            r["annotated_apo"] = True
    targets = sorted({r["target"] for r in all_candidates if r.get("annotated_apo")})
    for target in targets:
        candidates = sorted(
            [
                r
                for r in all_candidates
                if r["target"] == target and r.get("annotated_apo")
            ],
            key=lambda r: (r["resolution"], r["pdb"]),
        )
        holo = sorted((a.data / "complexes" / target).glob("*/metadata.json"))
        for meta_path in holo:
            meta = json.loads(meta_path.read_text())
            for r in candidates:
                if meta["pdb"] == r["pdb"]:
                    continue
                try:
                    result = prepare_candidate(
                        r, meta, meta_path.parent, a.data, a.cache
                    )
                    accepted.append(result)
                    break
                except (ValueError, RuntimeError, KeyError, IndexError) as e:
                    fail.append(
                        dict(
                            target=target,
                            query=meta["pdb"],
                            receiver=r["pdb"],
                            reason=str(e).split("\n")[0],
                        )
                    )
            else:
                continue
            break  # one explicit apo-holo experiment per target
    for name, v in (("admitted", accepted), ("failures", fail)):
        (a.output / (name + ".json")).write_text(json.dumps(v, indent=1) + "\n")
    print(len(accepted), len(fail))


if __name__ == "__main__":
    main()
