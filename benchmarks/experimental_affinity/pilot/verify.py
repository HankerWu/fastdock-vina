"""Verify all archived files, physical inputs and native result denominators without OpenFE."""
import hashlib
import json
import math
import tempfile
from pathlib import Path

from native_archive import unpack

ROOT = Path(__file__).resolve().parent


def read(name):
    return json.loads((ROOT / name).read_text())


def main():
    manifest = (ROOT / "SHA256SUMS").read_text().splitlines()
    for line in manifest:
        sha, name = line.split("  ", 1)
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != sha:
            raise ValueError(name)
    sel = read("selection.json")
    cohort = ROOT.parent / "assay_freeze.md"
    if cohort.is_file() and hashlib.sha256(cohort.read_bytes()).hexdigest() != sel["assay_freeze_sha256"]:
        raise ValueError("Different experimental cohort")
    coverage = read("prepared/parameter_coverage.json")["ligands"]
    if set(coverage) != {s[0] for s in sel["series"]}:
        raise ValueError("Incomplete parameter audit")
    for name, lig in coverage.items():
        q = lig["partial_charges_e"]
        terms = lig["assigned_terms"]
        if (len(q) != lig["atoms"] or not all(map(math.isfinite, q)) or abs(sum(q)) > 1e-6
            or not {"Bonds", "Angles", "ProperTorsions", "ImproperTorsions", "vdW"} <= set(terms)):
            raise ValueError(name)
    matched = read("startup/atom_map.json")["common"]
    rev = read("production_reverse/atom_map.json")["common"]
    if len(matched) != 11 or {str(v):int(k) for k,v in matched.items()} != rev:
        raise ValueError("Reverse map mismatch")
    summary = read("sampling.json")
    if summary["production_ready_edges"] or summary["binding_ddG_kcal_mol"] is not None:
        raise ValueError("Startup run cannot release a prediction")
    for leg in ["solvent", "complex"]:
        with tempfile.TemporaryDirectory() as d:
            restored = Path(d) / leg
            unpack(leg, restored)
            if summary[leg].get("production_iterations", 0):
                native = json.loads((restored / "result.json").read_text())
                result, = native["unit_results"].values()
                if summary[leg]["production_iterations"] != result["outputs"]["production_iterations"]:
                    raise ValueError(leg)
    print(f"{len(manifest)} file hashes, five full ligand assignments, invertible ring map, native archives verified")


if __name__ == "__main__":
    main()
