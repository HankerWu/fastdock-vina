"""Offline reconstruction from deposits, CCDs, all published coordinates and logs."""

from pathlib import Path
import json
import subprocess
import sys
import tarfile
import tempfile
from unittest.mock import patch

from panel import ARMS, HERE, checked_cases, external, verify
from counts import verify as check_counts
from inventory import inventory
from rerank import calculate


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)
        with tarfile.open(HERE / "inputs.tar.xz") as archive:
            archive.extractall(tmp, filter="data")
        for arm in ("primary", "cli_failure", "topology"):
            manifest = json.loads((tmp / arm / "manifest.json").read_text())
            assert len(manifest) == 2
            for row in manifest:
                assert (row["status"] == "ready") == (arm == "topology")
                for name, digest in row["sha256"].items():
                    assert (
                        external.run_panel.digest(tmp / arm / row["pdb"] / name)
                        == digest
                    )
        cases, excluded = checked_cases(tmp / "topology")
        assert len(cases) == 2 and not excluded
        inventory(tmp, tmp)
        result = HERE / "topology"
        read = external.evaluate.read
        for name in ("preparation.csv", "topology_contacts.csv", "scaffolds.csv"):
            assert (tmp / name).read_bytes() == (HERE / name).read_bytes()
        report = verify(tmp / "topology", result)
        assert report == json.loads((result / "independent.json").read_text())
        check_counts(result)
        for name in ("cells.csv", "ranks.csv"):
            (tmp / name).write_bytes((result / name).read_bytes())
        with patch.object(external.evaluate, "ARMS", ARMS):
            external.evaluate.summaries(tmp)
        for name in ("paired.csv", "paired_summary.csv", "summary.csv"):
            assert (tmp / name).read_bytes() == (result / name).read_bytes()
        best3 = {r["key"]: float(r["best3_A"]) for r in read(result / "best3.csv")}
        ranks = read(result / "ranks.csv")
        assert len(best3) == len(read(result / "cells.csv"))
        for key, num in best3.items():
            assert num == min(
                float(r["rmsd"])
                for r in ranks
                if r["key"] == key and int(r["rank"]) <= 3
            )
        calculate(tmp / "topology", tmp, tmp / "reranked", None)
        for file in (tmp / "reranked").iterdir():
            assert file.read_bytes() == (HERE / "rerank" / file.name).read_bytes()
        subprocess.run([sys.executable, str(HERE / "assay.py")], check=True)
        subprocess.run([sys.executable, str(HERE / "assay_sensitivity.py"), "--verify"], check=True)
        print(json.dumps(report))
