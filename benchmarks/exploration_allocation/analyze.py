"""Verify both native mechanisms and reproduce distribution, actual work and paired tables."""

import argparse
from importlib.util import spec_from_file_location, module_from_spec
import json
from pathlib import Path
import re
import sys
import tarfile
from tempfile import TemporaryDirectory
from analyze_trace import analyze as trace_analysis

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
spec = spec_from_file_location(
    "old_search_analysis", BENCH / "search_reconstruction_round/analyze.py"
)
old = module_from_spec(spec)
spec.loader.exec_module(old)
from evaluate import read, verify
from run_panel import csvfile


def compute(out):
    fixed = BENCH / "round_evaluation/fixed"
    data = []
    for r in old.observations():
        if r["panel"] == "fixed" and r["cohort"] != "default_completed":
            continue
        data.append(dict(r, arm="original_de" if r["arm"] == "candidate" else r["arm"]))
    for fam in ("USP7", "KEAP1"):
        for r in read(BENCH / "landscape_reconstruction" / fam / "cells.csv"):
            data.append(
                dict(
                    r,
                    panel=fam,
                    arm="original_de" if r["arm"] == "candidate" else r["arm"],
                )
            )
    audit = {}
    workers = []
    for role in ("blind", "allocation"):
        for panel in ("default", "eight", "KEAP1", "USP7"):
            folder = (
                fixed
                if panel == "default" and role == "allocation"
                else HERE / role / panel
            )
            if panel in ("default", "eight"):
                n = 65 if folder == fixed else 5 if panel == "default" else 80
                audit[f"{role}/{panel}"] = verify(folder, n)
                assert audit[f"{role}/{panel}"] == json.loads(
                    (folder / "verification.json").read_text()
                )
            with tarfile.open(folder / "raw.tar.xz") as tar:
                for r in read(folder / "cells.csv"):
                    if panel == "default" and r["cohort"] != "default":
                        continue
                    log = tar.extractfile(r["key"] + ".log").read().decode()
                    events = re.findall(r"Population renewals: steps([ 0-9]*)", log)
                    counts = [
                        dict(re.findall(r"(\w+)=(\d+)", s))
                        for s in re.findall(r"Search trajectory: [^\n]+", log)
                    ]
                    assert (
                        len(events) == len(counts) == (8 if panel == "default" else 3)
                    )
                    for i, (line, stage) in enumerate(zip(events, counts), 1):
                        assert i == int(stage["index"])
                        indices = list(map(int, line.split()))
                        assert all(
                            j % 8 == 0 and 0 < j < int(stage["steps"]) for j in indices
                        )
                        workers.append(
                            dict(
                                source=role,
                                panel=panel,
                                key=r["key"],
                                worker=i,
                                steps=stage["steps"],
                                restarts=len(indices),
                                trigger_steps=line.strip(),
                            )
                        )
                    section = {"default": "fixed", "eight": "eight_streams"}.get(
                        panel, panel
                    )
                    data.append(
                        dict(
                            r,
                            panel=section,
                            cohort="default_completed"
                            if panel == "default"
                            else r["cohort"],
                            arm="candidate" if role == "allocation" else role,
                        )
                    )
    old.validation.grouped_rows = lambda: data
    old.validation.analyze(out)
    csvfile(out / "workers.csv", workers)
    (out / "audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    trace_analysis(fixed, out)
    for fam in ("KEAP1", "USP7"):
        with TemporaryDirectory() as d:
            with tarfile.open(BENCH / "landscape_reconstruction/inputs.tar.xz") as tar:
                tar.extractall(d, filter="data")
            sys.path.insert(0, str(BENCH / "rebaseline_validation"))
            import external

            for role in ("allocation", "blind"):
                folder = HERE / role / fam
                assert external.verify(Path(d) / fam, folder) == json.loads(
                    (folder / "verification.json").read_text()
                )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    if p.parse_args().write:
        compute(HERE / "comparison")
    else:
        with TemporaryDirectory() as d:
            out = Path(d)
            compute(out)
            for f in out.iterdir():
                assert f.read_bytes() == (HERE / "comparison" / f.name).read_bytes(), (
                    f.name
                )
        print("Verified renewal, blind control and raw hunt geometry.")
