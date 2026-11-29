"""Verify the independent six-ligand preparation and 24 native search replays."""

import argparse
import json
import tarfile
import tempfile
from pathlib import Path

import extra
import run

HERE = extra.HERE


def matched(work):
    original = extra.rows(HERE / "extension/runs.csv")
    six = extra.rows(HERE / "extension/panel.csv")
    assert (work / "panel.csv").read_bytes() == (HERE / "extension/panel.csv").read_bytes()
    for r in six:
        assert run.digest(work / "prepared" / (r["compound"] + ".pdbqt")) == r["pdbqt_sha256"]
    expected = json.loads((HERE.parent / "block_validation/rebuild/candidate.json").read_text())
    subset = [r for r in original if r["engine"] == "candidate"]
    assert len(subset) == 24
    for row in subset:
        stem = work / "outputs/candidate/nominal" / "{receptor}_{compound}_{seed}".format(**row)
        rec = json.loads(stem.with_suffix(".json").read_text())
        assert rec["binary_sha256"] == expected["binary_sha256"]
        assert rec["valid"] and rec["output_sha256"] == row["output_sha256"] == run.digest(
            stem.with_suffix(".pdbqt")
        )
        assert all(
            int(row[k]) == rec[k] for k in ("modes", "hunt_evals", "second_evals", "explicit_evals")
        )
    print(
        f"Matched six regenerated inputs and all {len(subset)} full pools and E/G on the independent build."
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pack", type=Path)
    a = p.parse_args()
    archive = HERE / "extension/independent.tar.xz"
    if a.pack:
        matched(a.pack)
        with tarfile.open(archive, "w:xz") as tar:
            subset = ["panel.csv", "preparation.json", "outputs/candidate"]
            subset.extend(
                "prepared/" + r["compound"] + ".pdbqt" for r in extra.rows(a.pack / "panel.csv")
            )
            for k in subset:
                tar.add(a.pack / k, arcname=k)
    with tempfile.TemporaryDirectory() as d:
        with tarfile.open(archive) as tar:
            tar.extractall(d, filter="data")
        matched(Path(d))
