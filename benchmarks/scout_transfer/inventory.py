"""Recompute scaffold overlap, preparation losses and the distances of inferred links."""

from itertools import product
import json
from pathlib import Path
import sys
import tempfile
import tarfile

import numpy as np

from panel import BENCH, HERE, external
from meeko_topology import PAIRS

sys.path.insert(0, str(BENCH / "transition_round"))
import scaffolds


def xyz(line):
    return np.asarray([float(line[p : p + 8]) for p in (30, 38, 46)])


def inventory(root, out):
    summary, contacts = [], []
    for branch in ("primary", "cli_failure", "topology"):
        folder = root / branch
        for r in json.loads((folder / "manifest.json").read_text()):
            pdb = r["pdb"]
            summary.append(
                dict(
                    arm=branch,
                    pdb=pdb,
                    ligand=r["ligand"],
                    status=r["status"],
                    reason=r.get("reason", ""),
                    cpu_s=r["cpu_s"],
                    wall_s=r["wall_s"],
                    cohort_peak_kib=int(
                        (folder / "preparation_peak_kib.txt").read_text()
                    ),
                )
            )
            if branch != "topology":
                continue
            p = folder / pdb
            src = json.loads((p / "source.json").read_text())
            raw = (p / (pdb + ".pdb")).read_text().splitlines()
            prepared = (p / "chain-A.pdb").read_text().splitlines()
            lig = np.asarray(
                [
                    xyz(l)
                    for l in raw
                    if l.startswith("HETATM")
                    and l[17:20] == r["ligand"]
                    and l[21:27] == src["ligand_instance"]
                    and l[76:78].strip() not in ("H", "D")
                ]
            )
            for a, b in PAIRS[pdb]:
                for label, lines, chain in (
                    ("deposited", raw, src["chain"]),
                    ("prepared", prepared, "A"),
                ):

                    def atoms(n):
                        return [
                            l
                            for l in lines
                            if l.startswith("ATOM")
                            and l[21] == chain
                            and int(l[22:26]) == n
                            and l[16] in " A"
                            and l[76:78].strip() not in ("H", "D")
                        ]

                    dist, l, m = min(
                        (np.linalg.norm(xyz(l) - xyz(m)), l, m)
                        for l, m in product(atoms(a), atoms(b))
                    )
                    contacts.append(
                        dict(
                            pdb=pdb,
                            stage=label,
                            left=l[12:27].strip(),
                            right=m[12:27].strip(),
                            closest_inter_residue_A=dist,
                            min_distance_to_ligand_A=min(
                                np.linalg.norm(lig - xyz(i), axis=1).min()
                                for i in (l, m)
                            ),
                        )
                    )
    external.run_panel.csvfile(out / "preparation.csv", summary)
    external.run_panel.csvfile(out / "topology_contacts.csv", contacts)
    with tempfile.TemporaryDirectory() as d:
        archive = Path(d) / "query.tar.xz"
        with tarfile.open(archive, "w:xz") as t:
            for pdb in PAIRS:
                name = pdb + "/ligand.pdbqt"
                t.add(root / "topology" / name, arcname=name)
        history = [
            BENCH / "transition_validation/external/inputs.tar.xz",
            BENCH / "block_validation/inputs.tar.xz",
            BENCH / "landscape_reconstruction/inputs.tar.xz",
            BENCH / "allocation_transfer/inputs.tar.xz",
        ]
        external.run_panel.csvfile(
            out / "scaffolds.csv",
            scaffolds.render(archive, history, expected_ids=tuple(PAIRS)),
        )


if __name__ == "__main__":
    inventory(Path(sys.argv[1]), HERE)
