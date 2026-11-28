"""Re-execute and verify the 65 longitudinal release cells, including the five defaults."""

import argparse
import json
import resource
import sys
import tarfile
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "search_trial_panel"))
import panel

PREVIOUS = HERE.parent / "fork_structure/fixed/fixed"
COUNTERS = (
    "hunt_evals",
    "second_evals",
    "explicit_evals",
    "explicit_calls",
    "late_prescore",
)


def run(binary, work, dest, jobs):
    assert (
        panel.engine.digest(binary) == (PREVIOUS / "binary.sha256").read_text().strip()
    )
    raw = work / "raw"
    raw.mkdir(parents=True, exist_ok=False)
    dest.mkdir(parents=True, exist_ok=True)
    wall0, cpu0 = time.monotonic(), time.process_time()
    specs = list(panel.engine.panel(work / "fixtures"))
    prep = {
        "activity": "extract and verify prepared input bytes and derive evaluator-only references",
        "cpu_s": time.process_time() - cpu0,
        "wall_s": time.monotonic() - wall0,
        "peak_python_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    }
    assert len(specs) == 65
    specs.sort(key=lambda s: s[0] != "default")
    wall0 = time.monotonic()
    with ProcessPoolExecutor(jobs) as pool:
        data = list(
            pool.map(panel.run_cell, [("stable", binary, raw, s) for s in specs])
        )
    times = {
        "fixture_restore": prep,
        "execution_batch_wall_s": time.monotonic() - wall0,
        "child_cpu_s": sum(row["cpu_s"] for row, _ in data),
        "sum_process_wall_s": sum(row["wall_s"] for row, _ in data),
        "peak_job_rss_kib": max(row["peak_rss_kib"] for row, _ in data),
    }
    panel.dump(dest / "resources.json", times)
    for name, tbl in (
        ("cells", [r for r, _ in data]),
        ("ranks", [r for _, poses in data for r in poses]),
    ):
        panel.engine.csvfile(dest / (name + ".csv"), tbl)
    with tarfile.open(dest / "raw.tar.xz", "w:xz") as t:
        for f in sorted(raw.iterdir()):
            t.add(f, arcname=f.name)
    (dest / "binary.sha256").write_text(panel.engine.digest(binary) + "\n")
    panel.dump(dest / "independent_coordinates.json", panel.verify(dest, len(data)))


def verify(dest):
    independent = panel.verify(dest, 65)
    assert independent["verified_ranks"] == 569
    assert independent["maximum_RMSD_difference_A"] < 1e-9
    previous = {r["key"]: r for r in panel.read(PREVIOUS / "cells.csv")}
    rows = panel.read(dest / "cells.csv")
    assert len(rows) == len(previous) == 65
    assert (dest / "binary.sha256").read_bytes() == (
        PREVIOUS / "binary.sha256"
    ).read_bytes()
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp)
        with tarfile.open(dest / "raw.tar.xz") as t:
            t.extractall(base, filter="data")
        specs = {
            (s[0], s[2]["pdb"], s[3]["pdb"], s[-2]): s
            for s in panel.engine.panel(base / "inputs")
        }
        full_ranks = panel.read(dest / "ranks.csv")
        for r in rows:
            old = previous[r["key"].removesuffix("-stable") + "-candidate"]
            assert all(
                r[k] == old[k]
                for k in ("pool_sha256", "modes", "status", "cap", *COUNTERS)
            )
            assert r["status"] == "ok"
            pose = base / (r["key"] + ".pdbqt")
            assert panel.engine.digest(pose) == r["pool_sha256"]
            argv = json.loads((base / (r["key"] + ".argv.json")).read_text())
            assert ("--max_evals" in argv) == (r["cohort"] != "default")
            spec = specs[r["cohort"], r["query"], r["receiver"], int(r["seed"])]
            values = panel.engine.replay.reciprocal.measure(
                pose, spec[2]["serial"], spec[4]
            )
            saved = [float(a["rmsd"]) for a in full_ranks if a["key"] == r["key"]]
            assert len(values) == len(saved) == int(r["modes"])
            assert max(abs(a - b) for a, b in zip(values, saved)) < 1e-9
    print(
        f"Verified {len(rows)} identical release pools, {len(full_ranks)} modes and all stage counters."
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="action", required=True)
    cfg = sub.add_parser("run")
    for key in ("binary", "work", "dest"):
        cfg.add_argument(key, type=lambda s: Path(s).resolve())
    cfg.add_argument("--jobs", type=int, default=2)
    sub.add_parser("verify").add_argument("dest", type=Path)
    args = vars(p.parse_args())
    mode = args.pop("action")
    run(**args) if mode == "run" else verify(**args)
