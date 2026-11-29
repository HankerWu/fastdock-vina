"""Native blind four-source runs on the prospectively registered crystal structures."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "rebaseline_validation"))
import external_panel as registered

registered.PAIRS = {"ADRB2": [("2RH1", "CAU"), ("3D4S", "TIM")], "XIAP": [("3HL5", "9JZ")]}
registered.ACCESSIONS = {"ADRB2": "P07550", "XIAP": "P98170"}
registered.SEEDS = (190081, 190087, 190093, 190097)

base = registered.structures


def structures(fixtures):
    cases, exclusions = base(fixtures)
    for case in cases:
        lines = (fixtures / case["pdb"] / (case["pdb"] + ".pdb")).read_text().splitlines()
        segments = [(int(l[14:18]), int(l[20:24])) for l in lines if l.startswith("DBREF ")
                    and l[12] == case["chain"] and l[33:39].strip() == registered.ACCESSIONS[case["target"]]]
        case["ca"] = {k: v for k, v in case["ca"].items()
                      if any(lo <= int(k.split(":")[0]) <= hi for lo, hi in segments)}
    return cases, exclusions


if __name__ == "__main__":
    registered.structures = structures
    registered.main()
