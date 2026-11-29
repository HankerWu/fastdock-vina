"""Cognate-to-transferred reference decomposition; no search or fitting."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.spatial.distance import cdist

from common import SCORERS, atom_lines, coordinate_id, read, rescore, timed, write
from structure import transferred


def contacts(ligand_text, receptor_text):
    def heavy(text):
        lines = [l for l in atom_lines(text) if l.split()[-1] not in ("H", "HD")]
        xyz = np.array([[float(l[i : i + 8]) for i in (30, 38, 46)] for l in lines])
        return lines, xyz

    ll, lx = heavy(ligand_text)
    rl, rx = heavy(receptor_text)
    ds = cdist(lx, rx)
    i, j = np.unravel_index(np.argmin(ds), ds.shape)
    return dict(
        min_heavy_A=float(ds[i, j]),
        ligand_atom=ll[i][6:27].strip(),
        receptor_atom=rl[j][6:27].strip(),
        contacts_below_2A=int((ds < 2).sum()),
        contacts_below_1_5A=int((ds < 1.5).sum()),
    )


def run(work, out, probe, primary, inputs):
    fx = inputs / "fixtures"
    rows, receipts = [], []
    for ref in read(primary / "coordinates.csv"):
        if ref["role"] != "reference":
            continue
        q, r = ref["query"], ref["receptor"]
        meta = json.loads((fx / q / "preparation.json").read_text())
        ligand = fx / q / "ligand.pdbqt"
        block = transferred(ligand, meta, np.asarray(meta["mapped"]))
        uid = coordinate_id(block)
        values, jobs = rescore(
            work / q,
            probe,
            q,
            fx / q / "receptor.pdbqt",
            ligand,
            meta["center"],
            [24] * 3,
            {uid: block},
        )
        receipts.extend(jobs)
        cognate_contacts = contacts(block, (fx / q / "receptor.pdbqt").read_text())
        ref_path = inputs / "scores" / (q + "-" + r) / (ref["id"] + ".pdbqt")
        cross_contacts = contacts(
            ref_path.read_text(), (fx / r / "receptor.pdbqt").read_text()
        )
        for s in SCORERS:
            row = dict(
                target=ref["target"],
                query=q,
                receptor=r,
                scorer=s,
                cognate_id=uid,
                transferred_id=ref["id"],
                cognate_status=values[uid][s + "_status"],
                transferred_status=ref[s + "_status"],
            )
            if row["cognate_status"] == row["transferred_status"] == "POSE":
                for term in ("inter", "intra", "fixed"):
                    c = values[uid][s + "_" + term]
                    x = float(ref[s + "_" + term])
                    row.update(
                        {
                            term + "_cognate": c,
                            term + "_cross": x,
                            term + "_delta": x - c,
                        }
                    )
            row.update({"cognate_" + k: v for k, v in cognate_contacts.items()})
            row.update({"cross_" + k: v for k, v in cross_contacts.items()})
            rows.append(row)
    write(out / "terms.csv", rows)
    return receipts


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("probe", "structure_work", "primary_results", "work", "out"):
        p.add_argument(name, type=Path)
    a = p.parse_args()
    w, o = a.work.resolve(), a.out.resolve()
    timed(
        lambda: run(
            w,
            o,
            a.probe.resolve(),
            a.primary_results.resolve(),
            a.structure_work.resolve(),
        ),
        w,
        o,
    )
