"""Recompute four-source fixed and eight-stream panels from archived blind poses."""
import argparse
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path
import re
import tarfile
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
spec = spec_from_file_location("validation", BENCH / "transition_validation/analyze.py")
validation = module_from_spec(spec)
spec.loader.exec_module(validation)
from evaluate import read, verify
from run_panel import csvfile


def observations():
    controls = [r for r in validation.grouped_rows() if r["arm"] in ("official", "parent", "stable")
                and r["panel"] in ("fixed", "eight_streams")]
    for part, label, panel in (("fixed", "candidate", "fixed"), ("eight", "candidate", "eight_streams"),
                              ("redraw", "redraw", "eight_streams")):
        for row in read(HERE / part / "cells.csv"):
            controls.append(dict(row, panel=panel, arm=label))
            if row["cohort"] == "default":
                controls.append(dict(row, panel=panel, arm=label, cohort="default_completed"))
    return controls


def calculate(out):
    data = observations()
    primary = validation.grouped_rows
    validation.grouped_rows = lambda: data
    try:
        validation.analyze(out)
    finally:
        validation.grouped_rows = primary
    audit, counts = {}, []
    for name, n, source in (("fixed", 65, "candidate"), ("eight", 80, "candidate"), ("redraw", 80, "redraw")):
        part = HERE / name
        audit[name] = verify(part, n)
        assert audit[name] == json.loads((part / "verification.json").read_text())
        assert (part / "binary.sha256").read_text().strip() == json.loads(
            (HERE / (source + "-build.json")).read_text()
        )["binary_sha256"]
        with tarfile.open(part / "raw.tar.xz") as tar:
            for row in read(part / "cells.csv"):
                log = tar.extractfile(row["key"] + ".log").read().decode()
                workers = []
                for prefix in ("Search trajectory", "Hunt chain"):
                    workers.append([dict(re.findall(r"(\w+)=(\d+)", line)) for line in log.splitlines()
                                    if line.startswith(prefix + ":")])
                assert len(workers[0]) == len(workers[1])
                for trajectory, acceptance in zip(*workers):
                    assert trajectory["index"] == acceptance["index"]
                    counts.append(dict(panel=name, source=source, key=row["key"], **trajectory,
                                       accepted=acceptance["accepted"]))
    clean, native = HERE / "clean-eight", HERE / "eight"
    audit["clean-eight"] = verify(clean, 80)
    assert audit["clean-eight"] == audit["eight"]
    for file in ("binary.sha256", "ranks.csv"):
        assert (clean / file).read_bytes() == (native / file).read_bytes()
    tracked = ("key", "pool_sha256", "status", "hunt_evals", "second_evals", "explicit_evals")
    def signatures(folder):
        return sorted(tuple(r[f] for f in tracked) for r in read(folder / "cells.csv"))
    assert signatures(clean) == signatures(native)
    csvfile(out / "trajectories.csv", counts)
    (out / "audit.json").write_text(json.dumps(audit, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    if p.parse_args().write:
        calculate(HERE / "comparison")
    else:
        with TemporaryDirectory() as d:
            out = Path(d)
            calculate(out)
            for f in out.iterdir():
                assert f.read_bytes() == (HERE / "comparison" / f.name).read_bytes(), f.name
        print("Verified candidate, redraw and all historical four-source comparisons.")
