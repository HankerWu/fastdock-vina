"""Collect matched native/diagnostic pools, same worker RNG and search counts."""

import argparse
import gzip
import json
import os
from pathlib import Path
import sys
import tarfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "rebaseline_search"))
from fixed import panel

sys.path.insert(0, str(HERE.parent / "landscape_reconstruction"))
sys.argv.append("--expanded")
from holdout import external_panel


def run(arm, binary, work, out, extension):
    import external

    raw = work / "raw"
    raw.mkdir(exist_ok=False, parents=True)
    fixtures = work / "fixtures"
    external.structures = external_panel.structures
    with tarfile.open(HERE.parent / "landscape_reconstruction/inputs.tar.xz") as tar:
        tar.extractall(fixtures, filter="data")
    data = fixtures / "KEAP1"
    structures, _ = external.structures(data)
    seeds = (291211, 291217, 291223) if extension else (291201,)
    cases = [
        ("reciprocal", data, q, r, panel.replay.reciprocal.reference(q, r), seed, 12000)
        for q in structures
        for r in structures
        if q != r
        for seed in seeds
    ]
    if arm == "allocation" and not extension:
        defaults = sorted(
            [s for s in panel.panel(fixtures / "fixed") if s[0] == "default"],
            key=lambda s: s[2]["pdb"],
        )
        cases += defaults[:2]
    out.mkdir(parents=True, exist_ok=True)
    manifest = []
    for spec in cases:
        kind, _, q, r, ref, seed, _ = spec
        role = "parent" if arm == "parent" else "candidate"
        name = f"{kind}-{q['pdb']}-{r['pdb']}"
        if extension:
            name += f"-{seed}"
        trace = work / (name + ".txt")
        os.environ["FASTDOCK_TRACE"] = str(trace)
        if kind == "reciprocal":
            os.environ["FASTDOCK_TRACE_ALL"] = "1"
        else:
            os.environ.pop("FASTDOCK_TRACE_ALL", None)
        row, ranks = panel.dock((role, binary, raw, spec), timeout_s=900)
        assert row["status"] == "ok", row
        reference = dict(serial=q["serial"], mappings=ref.tolist())
        name = trace.stem
        (out / (name + ".references.json")).write_text(json.dumps(reference) + "\n")
        with (
            trace.open("rb") as source,
            gzip.open(out / (name + ".txt.gz"), "wb", compresslevel=4) as dest,
        ):
            import shutil

            shutil.copyfileobj(source, dest)
        key = row["key"]
        for ext in [".pdbqt", ".log"]:
            (out / (name + ext)).write_bytes((raw / (key + ext)).read_bytes())
        manifest.append(dict(name=name, **row))
    panel.csvfile(out / "manifest.csv", manifest)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("arm", choices=["allocation", "blind", "de", "parent"])
    for name in ["binary", "work", "out"]:
        p.add_argument(name, type=lambda s: Path(s).resolve())
    p.add_argument("--extension", action="store_true")
    args = p.parse_args()
    run(**vars(args))
