"""Rebuild the domain-matched BRD4 BD2 receptor from its deposited coordinates."""
import argparse
import gzip
import sys
from pathlib import Path

BENCH = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(BENCH))
from prepare import one


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache", type=Path)
    p.add_argument("structures", type=Path)
    a = p.parse_args()
    a.cache.mkdir(parents=True, exist_ok=True)
    metadata = one(dict(target="BRD4", pdb="6VIX", chain="A", frozen_component="QYV"), a.cache, a.structures, set())
    pdb = gzip.decompress((a.cache / "6VIX.pdb.gz").read_bytes()).decode().splitlines()
    if not any(line.startswith("DBREF  6VIX A  352   457") and "O60885" in line for line in pdb):
        raise ValueError("BD2 residue/UniProt mapping changed")
    if not metadata["deposition_ligand_id"].startswith("QYV A"):
        raise ValueError("Receptor chain and deposited ligand chain differ")
    print(metadata["deposition_ligand_id"], metadata["center"], metadata["pdb_sha256"])


if __name__ == "__main__":
    main()
