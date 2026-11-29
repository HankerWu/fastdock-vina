"""Freeze candidate structures and compare them against every prepared old roster pocket."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import itertools
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from release import gemmi, gemmi_residues, pocket, similarity
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold


def compact(meta, base):
    folder = base / "complexes" / meta["target"] / meta["pdb"]
    fp, _ = pocket(meta, folder / "receptor.pdbqt")
    return {"pdb":meta["pdb"], "scaffold":meta["scaffold"],
            "fp":[[*k, v] for k, v in sorted(fp.items())]}


def profiles(old, new, families):
    records = {}
    for data, annotations, roster in (
        (old, json.loads((old/"families.json").read_text()), HERE.parent/"target_roster.tsv"),
        (new, json.loads(families.read_text()), HERE/"roster.tsv"),
    ):
        with roster.open() as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                gene, acc = row["target"], row["uniprot"]
                info = annotations[acc]
                record = dict(target=gene, uniprot=acc, family=row["family"],
                              pfam=info.get("pfam", []), seq=info.get("sequence", ""), structures=[])
                status = data / "status" / (gene + ".json")
                passed = json.loads(status.read_text())["passed"] if status.is_file() else []
                for pdb in passed:
                    meta = json.loads((data / "complexes" / gene / pdb / "metadata.json").read_text())
                    record["structures"].append(compact(meta, data))
                records[gene] = record
    return records


def compare(records, out, affinity_labels):
    exposed = {k for k in records} - {r["target"] for r in csv.DictReader((HERE/"roster.tsv").open(),delimiter="\t")}
    pairs = []
    fp = lambda s: Counter({tuple(row[:3]):row[3] for row in s["fp"]})
    # Affinity-ligand scaffolds can connect panels even when their cognate ligand differs.
    with affinity_labels.open() as f:
        label_scaffolds = {}
        for row in csv.DictReader(f):
            mol = Chem.MolFromSmiles(row["smiles"])
            label_scaffolds.setdefault(row["target"], set()).add(MurckoScaffold.MurckoScaffoldSmiles(mol=mol))
    for ta in sorted(records.keys() - exposed):
        a = records[ta]
        for tb in sorted(records):
            if ta == tb or (tb not in exposed and tb < ta):
                continue
            b = records[tb]
            shared = sorted(set(a["pfam"]) & set(b["pfam"]))
            s, t = a["seq"], b["seq"]
            seq = (gemmi.align_string_sequences(gemmi_residues(s), gemmi_residues(t), [], gemmi.AlignmentScoring("b")).match_count / max(len(s),len(t))) if s and t else None
            pk = max((similarity(fp(x), fp(y)) for x, y in itertools.product(a["structures"],b["structures"])), default=None)
            scaffolds = sorted({x["scaffold"] for x in a["structures"]} & ({y["scaffold"] for y in b["structures"]} | label_scaffolds.get(tb,set())))
            linked = bool(shared or (seq is not None and seq >= 0.40) or (pk is not None and pk >= 0.65) or scaffolds)
            pairs.append(dict(target=ta, other=tb, old=int(tb in exposed), pfam="|".join(shared), global_identity=seq,
                              pocket_jaccard=pk, shared_scaffold="|".join(scaffolds), linked=int(linked)))
    with (out/"isolation_pairs.csv").open("w") as stream:
        writer=csv.DictWriter(stream, fieldnames=list(pairs[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(pairs)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--old", type=Path, help="Complete preceding acquisition work directory")
    p.add_argument("--new", type=Path)
    p.add_argument("--families", type=Path)
    p.add_argument("--profiles", type=Path, help="Use the released snapshot for offline recomputation")
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    if a.profiles:
        records = json.loads(gzip.decompress(a.profiles.read_bytes()))
    else:
        records = profiles(a.old, a.new, a.families)
        raw = (json.dumps(records, sort_keys=True, separators=(",",":"))+"\n").encode()
        (a.out/"isolation_profiles.json.gz").write_bytes(gzip.compress(raw,mtime=0))
    compare(records, a.out, HERE.parent/"affinity/labels.csv")

if __name__ == "__main__":
    main()
