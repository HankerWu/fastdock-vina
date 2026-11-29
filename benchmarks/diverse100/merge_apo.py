"""Append apo rows for already selected target/ligand pairs without changing selection."""

import argparse
import csv
import json
from pathlib import Path


def merge(core, apo, dest):
    with core.open() as f:
        reader = csv.DictReader(f)
        rows = list(reader)
        fields = reader.fieldnames
    holo = {
        (r["target"], r["ligand_pdb"]): r for r in rows if r["task_type"] == "cognate"
    }
    admitted = []
    unselected = []
    for a in json.loads(apo.read_text()):
        pair = (a["target"], a["query"])
        if pair not in holo:
            unselected.append(pair)
            continue
        record = dict(holo[pair])
        record.update(
            task_id=f"{pair[0]}_{pair[1]}_apo_{a['receiver']}",
            task_type="apo_holo",
            receptor=a["receptor"],
            ligand=a["ligand"],
            reference=a["reference"],
            receiver_pdb=a["receiver"],
        )
        record.update(
            {
                f"center_{axis}": round(value, 6)
                for axis, value in zip("xyz", a["center"], strict=True)
            }
        )
        rows.append(record)
        admitted.append(a)
    with dest.open("w") as f:
        w = csv.DictWriter(f, fields, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    dest.with_name("apo_selected.json").write_text(
        json.dumps(admitted, indent=1) + "\n"
    )
    dest.with_name("apo_unselected.json").write_text(
        json.dumps(unselected, indent=1) + "\n"
    )
    print(len(rows), len(admitted))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("core", "apo", "dest"):
        p.add_argument(name, type=Path)
    a = p.parse_args()
    merge(a.core, a.apo, a.dest)
