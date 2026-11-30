"""Re-execute the four prespecified engine profiles at their default MGAM budgets."""

import argparse
import json
import sys
import tarfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "native"))
from run import launch, sha


def execute(a):
    a.work.mkdir(parents=True, exist_ok=True)
    with tarfile.open(HERE.parent / "raw.tar.xz") as archive:
        members = [
            m
            for m in archive.getmembers()
            if m.name.startswith("inputs/") or m.name == "freeze.json"
        ]
        archive.extractall(a.work, members=members, filter="data")
    (a.work / "raw").mkdir(exist_ok=True)
    plan = json.loads((a.work / "freeze.json").read_text())
    for path, h in plan["sha256"].items():
        if path.startswith("inputs/"):
            assert sha(a.work / path) == h
    arch = json.loads(a.bins.read_text())
    binaries = {k: Path(arch[k]).resolve() for k in ("official", "parent", "stable")}
    binaries["halton"] = a.candidate.resolve()
    hashes = {k: sha(v) for k, v in binaries.items()}
    assert hashes == {
        "official": "1eadadbc14e0f442620610062e2d09072a59d8c87a9817be3b99d39dd0e7a20e",
        "parent": "0c1f72d4c2ddae5a0372baaa582bf38c92032527e6128a49ab14dc049427886b",
        "stable": "7e4628dbde385430af9ba56dd80c9c3384fa75744018517c350cc10f0f985615",
        "halton": "e91675e145b7a9e1488fa062033d29a60bc17c7b7f5eae9742b19d658d036d1c",
    }
    jobs = [
        (
            "native",
            t,
            arm,
            410017,
            [
                v
                for k in ("center", "size")
                for axis in "xyz"
                for v in ("--" + k + "_" + axis, str(t[k + "_" + axis]))
            ],
        )
        for arm in binaries
        for t in plan["tasks"]
    ]
    assert len(jobs) == 16
    with ThreadPoolExecutor(a.workers) as pool:
        list(pool.map(lambda cell: launch(cell, a.work, binaries, hashes, 900), jobs))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for x in ("work", "bins", "candidate"):
        p.add_argument("--" + x, type=Path, required=True)
    p.add_argument("--workers", type=int, default=4)
    a = p.parse_args()
    a.work = a.work.resolve()
    execute(a)
