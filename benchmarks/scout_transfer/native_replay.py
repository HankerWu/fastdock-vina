"""Reprepare all four assay ligands and run the independently built candidate on both endpoints."""

import argparse
from pathlib import Path
import json
import tempfile
import tarfile

from assay import OUT, prepare, NAMES, SEEDS
from panel import HERE, external, run


def replay(binary):
    with tempfile.TemporaryDirectory() as d:
        root = Path(d)
        with tarfile.open(HERE / "inputs.tar.xz") as t:
            t.extractall(root / "inputs", filter="data")
        fixtures = root / "inputs/topology"
        run(fixtures, root / "new", "candidate", binary)
        old = {
            r["key"]: r
            for r in external.evaluate.read(HERE / "topology/cells.csv")
            if r["arm"] == "candidate"
        }
        repeat = external.evaluate.read(root / "new/candidate/cells.csv")
        assert len(repeat) == len(old) == 8
        fields = (
            "pool_sha256",
            "hunt_evals",
            "second_evals",
            "explicit_evals",
            "first",
            "best",
        )
        for r in repeat:
            assert all(r[f] == old[r["key"]][f] for f in fields)
        with tarfile.open(OUT / "raw.tar.xz") as t:
            t.extractall(root / "aff", filter="data")
        new = root / "fresh"
        prepare(fixtures, new)
        raws = root / "aff/raw"
        for p in (new / "prepared").iterdir():
            assert p.read_bytes() == (root / "aff/prepared" / p.name).read_bytes()
        for n in NAMES:
            for s in SEEDS:
                key = f"{n}_{s}_candidate"
                old = json.loads((raws / (key + ".json")).read_text())
                cmd = old["args"]
                cmd[0] = str(binary.resolve())
                for opt in ("--ligand", "--receptor", "--config"):
                    i = cmd.index(opt) + 1
                    cmd[i] = str(new / "prepared" / Path(cmd[i]).name)
                out = new / (key + ".pdbqt")
                cmd[cmd.index("--out") + 1] = str(out)
                cost = external.run_panel.execute(cmd, new / (key + ".log"), 180)
                assert (
                    cost["status"] == "ok"
                    and external.run_panel.digest(out) == old["pool_sha256"]
                )
                import re

                for count in ("hunt_evals", "second_evals", "explicit_evals"):
                    pattern = r"\b" + count + r"=(\d+)"
                    assert re.findall(
                        pattern, (new / (key + ".log")).read_text()
                    ) == re.findall(pattern, (raws / (key + ".log")).read_text())
        return dict(
            elf_sha256=external.run_panel.digest(binary),
            structural_pools_reproduced=8,
            affinity_pools_reproduced=8,
            independently_reprepared_ligands=4,
            all_three_stage_counts_reproduced=True,
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("binary", type=Path)
    args = p.parse_args()
    print(json.dumps(replay(args.binary), indent=2))
