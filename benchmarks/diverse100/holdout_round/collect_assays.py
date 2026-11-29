"""Apply the preceding ChEMBL 37 selection on a separately pinned accession roster."""
import csv
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "affinity"))
import collect

if __name__ == "__main__":
    with (HERE / "roster.tsv").open() as stream:
        collect.TARGETS = {
            row["target"]: row["uniprot"]
            for row in csv.DictReader(stream, delimiter="\t")
        }
    collect.main()
