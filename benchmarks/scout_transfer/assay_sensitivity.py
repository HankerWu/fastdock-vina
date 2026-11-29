"""Diagnose each frozen CRBN pair using the source fit and each native seed."""

import csv
from decimal import Decimal
from hashlib import sha256
from io import StringIO
from pathlib import Path
from statistics import median
import sys
import tarfile

from openpyxl import load_workbook

ASSAY = Path(__file__).resolve().parent / "assay"
SEEDS = (293071, 293083)
ARMS = ("official", "parent", "stable", "de", "blind", "detached", "candidate")
PAIRS = (("S-LEN-d3", "R-LEN-d3"), ("S-CC-885-d3", "R-CC-885-d3"))


def certificate():
    workbook = ASSAY / "Table_S1.xlsx"
    assert sha256(workbook.read_bytes()).hexdigest() == (
        "8812471a97c4ad74f6d1203629360e048de1ee7438526964416ca7e651549837"
    )
    sheet = load_workbook(workbook, read_only=True, data_only=True).active
    header, *rows = sheet.values
    assert header[18:21] == ("KD (nM)", "+Error", "-Error")
    labels = {row[4]: row for row in rows if row[3] == "CRBN"}
    with (ASSAY / "pairs.csv").open() as f:
        registered = {
            (r["arm"], r["group"]): r for r in csv.DictReader(f)
            if r["group"] != "two_batch_sensitivity"
        }
    result = []
    with tarfile.open(ASSAY / "raw.tar.xz") as archive:
        for strong, weak in PAIRS:
            s, w = labels[strong], labels[weak]
            assert s[2] == w[2]
            reported_ratio = w[18] / s[18]
            edge_ratio = (w[18] - w[20]) / (s[18] + s[19])
            for arm in ARMS:
                margins = []
                for seed in SEEDS:
                    scores = []
                    for name in (strong, weak):
                        path = f"raw/{name}_{seed}_{arm}.pdbqt"
                        with archive.extractfile(path) as f:
                            remark = next(line for line in f if line.startswith(b"REMARK VINA RESULT:"))
                        scores.append(Decimal(remark.split()[3].decode()))
                    margins.append(scores[1] - scores[0])
                # For two seeds, the per-molecule median difference equals the mean of paired gaps.
                combined = median(margins)
                primary = registered[arm, s[2]]
                assert (primary["strong"], primary["weak"]) == (strong, weak)
                assert abs(float(combined) - float(primary["margin"])) < 1e-12
                result.append(dict(
                    arm=arm, batch=s[2], strong=strong, weak=weak,
                    KD_ratio=f"{reported_ratio:.3f}", fit_edge_ratio=f"{edge_ratio:.3f}",
                    gap_293071=margins[0], gap_293083=margins[1],
                    two_seed_gap=combined, seeds_with_positive_gap=sum(v > 0 for v in margins),
                ))
    out = StringIO()
    writer = csv.DictWriter(out, fieldnames=result[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(result)
    return out.getvalue()


if __name__ == "__main__":
    output = certificate()
    if sys.argv[1:] == ["--verify"]:
        assert output == (ASSAY / "seed_sensitivity.csv").read_text()
        print("Verified two fitted CRBN pairs and 56 native single-seed scores.")
    else:
        sys.stdout.write(output)
