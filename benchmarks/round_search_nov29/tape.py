"""Replay both mixed arms under the real parent's fixed random streams and absolute inputs."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path
import sys
import tarfile

HERE = Path(__file__).resolve().parent
HISTORY = HERE.parent / "exhaustion_transition"
UP = HISTORY / "results/traces"
sys.path.insert(0, str(HISTORY))
from run_panel_traces import panel, run_cell
from pack import pack_cell, unpack


def donor(work, cell):
    donor_name = "parent-parent-native"
    dest = work / donor_name / cell
    dest.mkdir(parents=True)
    arms = list(unpack(UP, cell, "arms"))
    events = unpack(UP, cell, "event").T
    conf = unpack(UP, cell, "conf").T
    with tarfile.open(UP / (cell + ".cli.tar.xz")) as tar:
        for worker in (1, 2, 3):
            name = f"tape.{worker}"
            (dest / name).write_bytes(tar.extractfile(donor_name + "/" + name).read())
            states = [
                s[4]
                for s in events
                if s[0] == arms.index(donor_name)
                and s[1] == worker
                and s[2] == ord("P")
            ]
            with (dest / f"proposals.{worker}").open("w") as f:
                for i in states:
                    f.write(" ".join(format(x, ".17g") for x in conf[i]) + "\n")


def run(bins, work, out, jobs):
    out.mkdir(parents=True, exist_ok=False)
    work.mkdir(parents=True, exist_ok=False)
    traces = out / "traces"
    traces.mkdir()
    cells = sorted(p.name.split(".")[0] for p in UP.glob("*.cli.tar.xz"))
    for cell in cells:
        donor(work, cell)
    specs = [s for s in panel.panel(work / "fixtures") if s[0] == "reciprocal"]
    config = [
        (role, "parent", mode, False)
        for mode in ("schedule", "absolute")
        for role in ("internal", "rigid")
    ]
    with ProcessPoolExecutor(jobs) as pool:
        results = list(
            pool.map(run_cell, [(c, s, bins, work) for c in config for s in specs])
        )
    panel.csvfile(out / "cells.csv", [r for r, _ in results])
    panel.csvfile(out / "ranks.csv", [r for _, rs in results for r in rs])
    # The donor is already archived upstream. Exclude it from packing the new observations.
    (work / "parent-parent-native").rename(work.with_name(work.name + "-donor"))
    # The absolute-input paths duplicate the registered prior reference exactly.
    # Preserve their independent hashes, commands, logs and outputs, with references to each trace.
    absolute = []
    for cell in cells:
        reference = {
            int(w): h
            for a, w, n, h in unpack(UP, cell, "trace_sha256")
            if a == "prior-parent-absolute"
        }
        with tarfile.open(out / (cell + ".absolute.tar.xz"), "w:xz") as tar:
            for role in ("internal", "rigid"):
                dest = work / (role + "-parent-absolute") / cell
                for fn in dest.iterdir():
                    if not fn.name.startswith("trace."):
                        tar.add(fn, arcname=role + "/" + fn.name)
                        continue
                    worker = int(fn.name.split(".")[1])
                    content = gzip.decompress(fn.read_bytes())
                    digest = hashlib.sha256(content).hexdigest()
                    if digest != reference[worker]:
                        tar.add(fn, arcname=role + "/" + fn.name)
                    absolute.append(
                        dict(
                            cell=cell,
                            role=role,
                            worker=worker,
                            bytes=len(content),
                            sha256=digest,
                            reference=reference[worker],
                            same=digest == reference[worker],
                        )
                    )
        for role in ("internal", "rigid"):
            (work / (role + "-parent-absolute") / cell).rename(
                work / (role + "-parent-absolute") / ("checked-" + cell)
            )
    panel.csvfile(out / "absolute.csv", absolute)
    with ProcessPoolExecutor(jobs) as pool:
        packed = list(pool.map(pack_cell, [(work, traces, c) for c in cells]))
    (traces / "summary.json").write_text(json.dumps(packed, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("bins", "work", "out"):
        p.add_argument(arg, type=lambda x: Path(x).resolve())
    p.add_argument("--jobs", type=int, default=2)
    run(**vars(p.parse_args()))
