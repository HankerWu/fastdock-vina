"""Validate and collect upstream E/G telemetry while matching every native affinity pool."""

import argparse
import csv
import hashlib
import json
import re
import tarfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIELDS = ("hunt_evals", "second_evals", "explicit_evals")


def digest(data):
    return hashlib.sha256(data).hexdigest()


def archive(work, out):
    with tarfile.open(out, "w:xz") as arc:
        for role in ("official", "parent"):
            for p in sorted((work / "outputs" / role / "nominal").iterdir()):
                # A matching native PDBQT can be recovered byte for byte from its preexisting archive.
                if p.suffix == ".pdbqt":
                    rec = json.loads(p.with_suffix(".json").read_text())
                    assert digest(p.read_bytes()) == rec["output_sha256"]
                else:
                    arc.add(p, arcname=str(p.relative_to(work)))


def check():
    result = []
    with tarfile.open(HERE / "affinity/counter_logs.tar.xz") as counts:
        for role in ("official", "parent"):
            with tarfile.open(HERE / "affinity" / (role + ".tar.xz")) as bare:
                members = [m for m in bare if m.name.endswith(".json")]
                assert len(members) == 140
                for m in members:
                    original = json.load(bare.extractfile(m))
                    seen = json.load(counts.extractfile(m.name))
                    assert (
                        seen["exit_status"] == 0
                        and seen["valid"]
                        and seen["modes"] == original["modes"]
                    )
                    assert seen["output_sha256"] == original["output_sha256"]
                    log = counts.extractfile(m.name[:-5] + ".log").read().decode()
                    values = {}
                    for k in FIELDS:
                        matches = re.findall(r"\b" + k + r"=(\d+)\b", log)
                        assert matches and sum(map(int, matches)) == seen[k]
                        values[k] = seen[k]
                    result.append(
                        dict(
                            engine=role,
                            receptor=seen["receptor"],
                            compound=seen["compound"],
                            seed=seen["seed"],
                            **values,
                            output_sha256=seen["output_sha256"],
                            bare_sha256=original["binary_sha256"],
                            counter_sha256=seen["binary_sha256"],
                            cpu_s=seen["user_s"] + seen["sys_s"],
                            wall_s=seen["wall_s"],
                            peak_rss_kib=seen["maxrss_kib"]
                        )
                    )
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--from-work", type=Path)
    a = p.parse_args()
    out = HERE / "affinity/upstream_counts.csv"
    if a.from_work:
        archive(a.from_work, HERE / "affinity/counter_logs.tar.xz")
        rows = check()
        with out.open("w", newline="") as h:
            writer = csv.DictWriter(h, fieldnames=rows[0])
            writer.writeheader()
            writer.writerows(rows)
    else:
        with out.open() as h:
            assert list(csv.DictReader(h)) == [
                {k: str(v) for k, v in r.items()} for r in check()
            ]
    print(
        "Verified all 280 upstream counter replays against native published coordinates."
    )
