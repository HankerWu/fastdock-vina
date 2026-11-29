"""Reconcile every DCIBzL analogue in Wang et al. Table 1 with the frozen FOLH1 panel."""
import argparse
import csv
import hashlib
import json
import xml.etree.ElementTree as ET
from pathlib import Path

HERE = Path(__file__).resolve().parent
XML_SHA256 = "aaf836d4c5ac168adc92c90591590673409d765f33925fe8063d7d0727ce6230"


def reconcile(xml, out):
    raw = xml.read_bytes()
    if hashlib.sha256(raw).hexdigest() != XML_SHA256:
        raise ValueError("Wang et al. PMC2818328.1 XML has changed")
    root = ET.fromstring(raw)
    with (HERE / "paper_intervals.csv").open() as f:
        registry = {r["compound"]: r for r in csv.DictReader(f)}
    freeze = json.loads((HERE / "freeze.json").read_bytes())
    admitted = {r["molecule"] for r in freeze["tasks"]}
    data = []
    for tr in root.findall(".//table-wrap//tbody/tr"):
        comp, ki, ci, *_ = ["".join(c.itertext()).strip() for c in tr.findall("td")]
        if not comp.startswith("32"):
            continue  # ZJ-43 and DCIBzL are reference comparators.
        lo, hi = ci.split("–")
        match = registry.get(comp)
        if match and tuple(float(match[k]) for k in ("Ki_nM","lower95_nM","upper95_nM")) != tuple(map(float,(ki,lo,hi))):
            raise ValueError(f"Published concentration or bounds differ for {comp}")
        name = match["molecule"] if match else ""
        status = ("in_scored_panel" if name in admitted else
                  "excluded_unspecified_stereochemistry" if match else
                  "outside_frozen_ChEMBL_exact_series")
        data.append(dict(compound=comp, Ki_nM=ki, lower95_nM=lo, upper95_nM=hi,
                         locked_ChEMBL_ID=name, status=status))
    if len(data) != 20 or len({r["compound"] for r in data}) != 20:
        raise ValueError("Unexpected Table 1 analogue count")
    with out.open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("xml",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    reconcile(a.xml,a.output)
