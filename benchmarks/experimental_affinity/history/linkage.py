"""Same-ligand pH response and pair contrasts, with reported-error boxes."""
import argparse
import csv
import itertools
import json
import math
from pathlib import Path

BENCH = Path(__file__).resolve().parents[2]


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def calculate():
    labels = read(BENCH / "diverse100/holdout_round/assay/folr1_itc.csv")
    predictions = read(BENCH / "research_rebuild/native/results/affinity_compounds.csv")
    per_ph = {}
    for row in labels:
        if row["protocol_group"] == "direct":
            per_ph[(row["pH"], row["ligand"])] = (float(row["Kd_nM"]), float(row["SD_nM"]))
    common = sorted({l for p, l in per_ph if ("7.4",l) in per_ph and ("6.5",l) in per_ph})
    responses = {}
    arms = ("official", "parent", "stable", "halton")
    for ligand in common:
        (low, low_err), (high, high_err) = (per_ph[p,ligand] for p in ("6.5","7.4"))
        assert min(low-low_err, high-high_err) > 0
        scores = {}
        for arm in arms:
            records = [r for r in predictions if r["target"] == "FOLR1" and r["compound"] == ligand
                       and r["engine"] == arm and r["method"] == "direct"]
            assert sorted(r["pH"] for r in records) == ["6.5", "7.4"]
            assert len({(r["receptor"],r["score"],r["completed"]) for r in records}) == 1
            scores[arm] = float(records[0]["score"])
        responses[ligand] = dict(delta_pKd_74_minus_65=math.log10(low/high),
                                 printed_error_box=[math.log10((low-low_err)/(high+high_err)),
                                                    math.log10((low+low_err)/(high-high_err))],
                                 identical_within_arm_scores=scores)
    pairs = []
    for a,b in itertools.combinations(common,2):
        ra,rb = responses[a],responses[b]
        ua,ub = ra["printed_error_box"],rb["printed_error_box"]
        ab = ra["delta_pKd_74_minus_65"]-rb["delta_pKd_74_minus_65"]
        pairs.append(dict(a=a,b=b,response_difference_a_minus_b=ab,
                          printed_error_box=[ua[0]-ub[1],ua[1]-ub[0]],
                          minimum_maximum_error_in_two_within_pH_gaps=abs(ab)/2))
    return dict(convention="response = pKd(7.4) - pKd(6.5), concentrations in same units",
                confidence="All reported +/- limits treated as simultaneous boxes, no probabilistic coverage assumed.",
                evidence="Historical exposed fixed-microstate scores; the same coordinate pools were reused.",
                responses=responses,pairs=pairs)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    args.output.write_text(json.dumps(calculate(),indent=2)+"\n")
