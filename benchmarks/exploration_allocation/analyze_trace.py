"""Recompute coverage, acceptance, publication and geometrically novel regions from raw hunts."""

import argparse
import csv
import sys
import tarfile
from tempfile import TemporaryDirectory
import gzip
import json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
TRACE = HERE / "trace"


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def save(path, records):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(records[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def workers(path):
    samples = []
    with gzip.open(path, "rt") as lines:
        for line in lines:
            fields = line.split()
            if fields[0] == "W":
                if samples:
                    yield serial, samples
                serial = list(map(int, fields[1:]))
                samples = []
            elif fields[0] == "H":
                samples.append(
                    dict(
                        step=int(fields[1]),
                        epoch=int(fields[2]),
                        energy=float(fields[3]),
                        xyz=np.asarray(fields[4:], dtype=float).reshape(-1, 3),
                        accepted=False,
                        saved=False,
                    )
                )
            elif line.strip() == "A":
                samples[-1]["accepted"] = True
            elif line.strip() == "S":
                assert samples[-1]["accepted"]
                samples[-1]["saved"] = True
            else:
                raise ValueError(line)
    yield serial, samples


def outcome(row, role, fixed):
    if row["cohort"] == "default":
        reference = fixed
    elif role in ("parent", "de"):
        reference = BENCH / "landscape_reconstruction/KEAP1"
    else:
        reference = HERE / role / "KEAP1"
    native = next(r for r in rows(reference / "cells.csv") if r["key"] == row["key"])
    for field in ("pool_sha256", "hunt_evals", "second_evals", "explicit_evals"):
        assert native[field] == row[field], (row["name"], role, field)
    return native


def fresh_references(work):
    sys.path.insert(0, str(BENCH / "rebaseline_search"))
    from fixed import panel

    refs = {}
    for kind, _, q, r, ref, _, _ in panel.panel(work / "fixed"):
        if kind == "default":
            refs[q["pdb"], r["pdb"]] = (q["serial"], ref)
    external_root = work / "external"
    with tarfile.open(BENCH / "landscape_reconstruction/inputs.tar.xz") as tar:
        tar.extractall(external_root, filter="data")
    sys.path.insert(0, str(BENCH / "landscape_reconstruction"))
    sys.argv.append("--expanded")
    from holdout import external_panel

    cases, _ = external_panel.structures(external_root / "KEAP1")
    for q in cases:
        for r in cases:
            if q != r:
                refs[q["pdb"], r["pdb"]] = (
                    q["serial"],
                    panel.replay.reciprocal.reference(q, r),
                )
    return refs


def analyze(fixed, out):
    with TemporaryDirectory() as d:
        references = fresh_references(Path(d))
    summaries = []
    regions = []
    for group in (
        "parent",
        "de",
        "blind",
        "allocation",
        "parent_extended",
        "de_extended",
    ):
        role = group.split("_")[0]
        folder = TRACE / group
        for row in rows(folder / "manifest.csv"):
            name = row["name"]
            native = outcome(row, role, fixed)
            ref = json.loads((folder / (name + ".references.json")).read_text())
            serial = ref["serial"]
            refs = np.asarray(ref["mappings"])
            certified_serial, certified_refs = references[row["query"], row["receiver"]]
            assert certified_serial == serial and np.allclose(
                refs, certified_refs, rtol=0, atol=1e-12
            )
            modes = []
            for block in (folder / (name + ".pdbqt")).read_text().split("ENDMDL")[:-1]:
                coords = {
                    int(l[6:11]): [float(l[i : i + 8]) for i in (30, 38, 46)]
                    for l in block.splitlines()
                    if l.startswith(("ATOM  ", "HETATM"))
                }
                modes.append([coords[i] for i in serial])
            modes = np.asarray(modes)
            distance = lambda x, y: np.sqrt(((x - y) ** 2).sum(axis=-1).mean(axis=-1))
            crystal = np.array([min(distance(m, refs)) for m in modes])
            assert abs(min(crystal) - float(native["best"])) < 1e-8
            for worker, (ids, hs) in enumerate(workers(folder / (name + ".txt.gz")), 1):
                assert set(ids) == set(serial)
                indices = [ids.index(i) for i in serial]
                assert [h["step"] for h in hs] == list(range(len(hs)))
                centers = np.empty((len(hs), len(serial), 3))
                used = 0
                epochs = {}
                for h in hs:
                    epoch = h["epoch"]
                    if epoch not in epochs:
                        epochs[epoch] = dict(
                            hunts=0,
                            accepted=0,
                            saved=0,
                            hunt_best=1e300,
                            accepted_best=1e300,
                            saved_best=1e300,
                            near_hunts=0,
                            near_accepted=0,
                            near_saved=0,
                            new_regions=0,
                            represented=0,
                            at_top=0,
                        )
                    summary = epochs[epoch]
                    xyz = h["xyz"][indices]
                    d = min(distance(xyz, refs))
                    for keep, label, count, hit in (
                        (True, "hunt_best", "hunts", "near_hunts"),
                        (h["accepted"], "accepted_best", "accepted", "near_accepted"),
                        (h["saved"], "saved_best", "saved", "near_saved"),
                    ):
                        if keep:
                            summary[label] = min(summary[label], d)
                            summary[count] += 1
                            summary[hit] += int(d <= 2)
                    if used and (distance(centers[:used], xyz) <= 2).any():
                        continue
                    centers[used] = xyz
                    used += 1
                    md = distance(modes, xyz)
                    rep = bool(min(md) <= 2)
                    top = bool(md[0] <= 2)
                    summary["new_regions"] += 1
                    summary["represented"] += int(rep)
                    summary["at_top"] += int(top)
                    regions.append(
                        dict(
                            arm=role,
                            seed=row["seed"],
                            case=name,
                            worker=worker,
                            epoch=epoch,
                            discovery_step=h["step"],
                            hunt_rmsd=d,
                            hunt_score=h["energy"],
                            hunt_accepted=int(h["accepted"]),
                            save_called=int(h["saved"]),
                            nearest_output_distance=min(md),
                            nearest_rank=int(np.argmin(md)) + 1,
                            top_distance=md[0],
                            represented=int(rep),
                            at_top=int(top),
                        )
                    )
                for epoch, summary in epochs.items():
                    summaries.append(
                        dict(
                            arm=role,
                            seed=row["seed"],
                            case=name,
                            worker=worker,
                            epoch=epoch,
                            printed_top1=crystal[0],
                            printed_oracle=min(crystal),
                            **{k: "" if v == 1e300 else v for k, v in summary.items()},
                        )
                    )
    out.mkdir(exist_ok=True, parents=True)
    save(out / "epochs.csv", summaries)
    save(out / "regions.csv", regions)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("fixed", type=Path)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    analyze(a.fixed, a.out)
