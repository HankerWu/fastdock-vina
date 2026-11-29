"""Audit aliases and all accession-mapped PDB identifiers in the pre-extension tree."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess

HERE = Path(__file__).resolve().parent
BASE = "44e5d89e0cf99b3459ca21c5c1dfe1ad9993328b"
ALIASES = {
    "ARG1": ["arginase I", "arginase-1", "arginase 1"],
    "FOLR1": ["FR-alpha", "folate receptor alpha", "folate receptor 1"],
    "FOLH1": ["PSMA", "GCP2", "GCPII", "glutamate carboxypeptidase II",
              "glutamate carboxypeptidase 2", "prostate-specific membrane antigen"],
    "SLC5A2": ["SGLT2", "SGLT-2", "sodium/glucose cotransporter 2"],
}

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo", type=Path)
    p.add_argument("cache", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    hits = []
    terms = {}
    with (HERE / "roster.tsv").open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            gene, acc = row["target"], row["uniprot"]
            raw = (args.cache / (acc + ".json")).read_bytes()
            entries = json.loads(raw)[acc]
            ids = {r["pdb_id"].upper() for r in entries}
            words = sorted(ids | {acc, gene} | set(ALIASES[gene]))
            terms[gene] = {"pdbe_sha256": hashlib.sha256(raw).hexdigest(), "terms": words}
            # -o avoids enormous matching lines from single-line manifests. Portable regex
            # uses literal alphanumerics, spaces, hyphens and slashes from the reviewed aliases.
            pattern = "|".join(w.replace(".", "[.]") for w in words)
            boundary_pattern = "(^|[^[:alnum:]])(" + pattern + ")([^[:alnum:]]|$)"
            filename_pattern = re.compile(r"(?<![A-Za-z0-9])(?:" + pattern + r")(?![A-Za-z0-9])", re.I)
            result = subprocess.run(["git", "-C", str(args.repo), "grep", "--threads=1",
                                     "-o", "-I", "-i", "-E", boundary_pattern, BASE,
                                     "--", "benchmarks", "docs"], capture_output=True)
            if result.returncode not in (0, 1):
                raise RuntimeError(result.stderr.decode())
            matches = set()
            for line in result.stdout.decode().splitlines():
                _, path, token = line.split(":", 2)
                matches.add((path, re.sub(r"^[^A-Za-z0-9]|[^A-Za-z0-9]$", "", token).upper()))
            names = subprocess.check_output(["git", "-C", str(args.repo), "ls-tree", "-r", "--name-only",
                                             BASE, "benchmarks", "docs"]).decode().splitlines()
            for path in names:
                matches.update((path, token.upper()) for token in filename_pattern.findall(path))
            hits.extend({"target": gene, "path": path, "token": token}
                        for path, token in sorted(matches))
    args.out.mkdir(parents=True, exist_ok=True)
    with (args.out / "exposure.csv").open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=["target", "path", "token"], lineterminator="\n")
        writer.writeheader()
        writer.writerows(hits)
    (args.out / "exposure_terms.json").write_text(json.dumps({"base":BASE, "queries":terms}, indent=2)+"\n")

if __name__ == "__main__":
    main()
