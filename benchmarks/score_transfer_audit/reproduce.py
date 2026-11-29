"""Fresh fixed-graph re-evaluation and source-level candidate replay against archived first poses."""

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile

from common import BENCH, HERE, read


def archive_logs(works, archive_path):
    with tarfile.open(archive_path, "w:xz") as tar:
        for group, src in works.items():
            for path in sorted(src.glob("*/*.log")):
                tar.add(path, arcname=group + "/" + path.parent.name + "/" + path.name)


def run(probe, stable, work, candidate):
    work.mkdir(parents=True, exist_ok=False)
    expected = HERE / "results"
    results = work / "results"
    results.mkdir()

    def execute(script, *args):
        subprocess.run(
            [sys.executable, script, *args],
            check=True,
            env={**os.environ, "OPENBLAS_NUM_THREADS": "1"},
        )

    candidate_raw = expected / "affinity/candidate_nominal.tar.xz"
    if candidate:
        # Timing is remeasured; the released pools and all E/G counters must match.
        search_work = work / "search"
        execute(
            BENCH / "cumulative/affinity/run.py",
            search_work,
            "--prepare",
            "--engine",
            "candidate",
            "--binary",
            candidate,
            "--stage",
            "nominal",
            "--jobs",
            "2",
        )
        archived = tarfile.open(candidate_raw)
        for path in sorted((search_work / "outputs/candidate/nominal").glob("*.json")):
            prev = json.load(archived.extractfile(str(path.relative_to(search_work))))
            current = json.loads(path.read_text())
            assert all(
                current[k] == prev[k]
                for k in (
                    "output_sha256",
                    "modes",
                    "hunt_evals",
                    "second_evals",
                    "explicit_evals",
                    "top_score",
                )
            )
        archived.close()
    primary = work / "s6"
    extended = work / "s7"
    ctrl = work / "control"
    aff = work / "affinity"
    execute(HERE / "structure.py", probe, primary, results / "structure")
    execute(
        HERE / "structure.py",
        probe,
        extended,
        results / "extended",
        "--candidate",
        BENCH / "rebaseline_search/preimage",
    )
    execute(
        HERE / "reference_control.py",
        probe,
        primary,
        results / "structure",
        ctrl,
        results / "control",
    )
    execute(HERE / "affinity.py", probe, candidate_raw, aff, results / "affinity")
    execute(HERE / "check_cli.py", stable, work / "cli", primary, aff, results)
    compared = []
    for directory in ("structure", "extended", "control", "affinity"):
        for file in sorted((results / directory).glob("*.csv")):
            rel = file.relative_to(results)
            assert file.read_bytes() == (expected / rel).read_bytes(), rel
            compared.append(str(rel))
    a = read(results / "cli_crosscheck.csv")
    b = read(expected / "cli_crosscheck.csv")
    assert [
        [r[k] for k in ("case", "scorer", "reference", "id", "probe", "native_cli")]
        for r in a
    ] == [
        [r[k] for k in ("case", "scorer", "reference", "id", "probe", "native_cli")]
        for r in b
    ]
    archive_logs(
        {
            "structure": primary / "scores",
            "extended": extended / "scores",
            "control": ctrl,
            "affinity": aff / "scores",
        },
        results / "scoring_logs.tar.xz",
    )
    print("Fresh scored tables reproduced:", ", ".join(compared))
    print(
        "Native independent CLI scores:",
        len(a),
        "; candidate 140-pool re-docking:",
        bool(candidate),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("probe", "stable", "work"):
        p.add_argument(name, type=lambda v: Path(v).resolve())
    p.add_argument("--candidate", type=lambda v: Path(v).resolve())
    run(**vars(p.parse_args()))
