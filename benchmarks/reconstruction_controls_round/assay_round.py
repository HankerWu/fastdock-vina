"""Run and independently verify complete candidate affinity panels alongside the frozen native controls."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import shutil
import sys
import tarfile
import tempfile

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / "round_affinity_nov29"
sys.path.insert(0, str(PREVIOUS))
import analyze as old

run, extra, evaluate, verify = old.run, old.extra, old.evaluate, old.verify
PARTS = ("fixed", "extension")
ARCHIVE = {"fixed": "frozen", "extension": "extension"}


def candidate(work, binary, stage, jobs):
    if stage == "extension":
        extra.dock((work / "extension").resolve(), "candidate", binary)
        return
    root = (work / "fixed").resolve()
    exe = binary.resolve(strict=True)
    destination = root / "outputs/candidate" / stage
    destination.mkdir(parents=True, exist_ok=True)
    sha = run.digest(exe)
    os.chdir(root)
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        list(
            pool.map(
                lambda cell: run.run_cell(cell, "candidate", exe, stage, 12000, sha),
                run.cells(stage),
            )
        )


def controls(work, binary, role):
    """Replay both BACE1 receptors and seeds with all six ligands; one native default check."""
    root = (work / role).resolve()
    exe = binary.resolve(strict=True)
    run.prepare(root)
    sha = run.digest(exe)
    assert (
        sha
        == json.loads((HERE / "rebuild" / (role + ".json")).read_text())[
            "binary_sha256"
        ]
    )
    os.chdir(root)
    for stage in ("nominal", "default"):
        dest = root / "outputs" / role / stage
        dest.mkdir(parents=True)
        cells = [j for j in run.cells(stage) if j[1]["assay"] == "CHEMBL2015090"]
        if stage == "default":
            cells = sorted(cells, key=lambda j: j[1]["compound"])[:1]
        for j in cells:
            run.run_cell(j, role, exe, stage, 12000, sha)


def pack(work, candidate_sha):
    for part in PARTS:
        source = work / part
        out = HERE / part
        out.mkdir(exist_ok=True)
        if part == "extension":
            shutil.copyfile(source / "preparation.json", out / "preparation.json")
            assert (PREVIOUS / "extension/panel.csv").read_bytes() == (
                source / "panel.csv"
            ).read_bytes()
        with tarfile.open(out / "candidate.tar.xz", "w:xz") as tar:
            for p in sorted((source / "outputs/candidate").glob("*/*")):
                if p.suffix == ".json":
                    assert json.loads(p.read_text())["binary_sha256"] == candidate_sha
                tar.add(p, arcname=p.relative_to(source))
    with tarfile.open(HERE / "baseline_replay.tar.xz", "w:xz") as tar:
        for arm in run.ENGINES[:-1]:
            src = work / "replays" / arm
            for p in sorted((src / "outputs" / arm).glob("*/*")):
                tar.add(p, arcname=p.relative_to(src))


def analyze(part, out, candidate_sha):
    prior = PREVIOUS / ARCHIVE[part]
    with tempfile.TemporaryDirectory() as temp:
        work = Path(temp)
        run.prepare(work)
        with tarfile.open(prior / "raw.tar.xz") as tar:
            # Only official, parent and pre-round stable are scientific controls for this round.
            keep = [m for m in tar if not m.name.startswith("outputs/candidate")]
            tar.extractall(work, members=keep, filter="data")
        old.extract(HERE / part / "candidate.tar.xz", work)
        oldsource = verify.SOURCE
        oldcells = evaluate.cells
        try:
            evaluate.ENGINES = run.ENGINES
            evaluate.STAGES = (
                ("nominal", "default") if part == "fixed" else ("nominal",)
            )
            if part == "extension":
                evaluate.cells = lambda stage: extra.cells(work)
                verify.SOURCE = work
                shutil.copyfile(run.SOURCE / "sources.json", work / "sources.json")
                assert (work / "panel.csv").read_bytes() == (
                    prior / "panel.csv"
                ).read_bytes()
                for row in extra.rows(work / "panel.csv"):
                    assert (
                        run.digest(work / "prepared" / (row["compound"] + ".pdbqt"))
                        == row["pdbqt_sha256"]
                    )
            evaluate.analyze(work, out)
            receipt = verify.independent(work, out)
            pools = extra.rows(out / "runs.csv")
            expected = {
                a: json.loads((HERE / "rebuild" / (a + ".json")).read_text())[
                    "binary_sha256"
                ]
                for a in run.ENGINES[:-1]
            }
            expected["candidate"] = candidate_sha
            for r in pools:
                path = (
                    work
                    / "outputs"
                    / r["engine"]
                    / r["stage"]
                    / f"{r['receptor']}_{r['compound']}_{r['seed']}.json"
                )
                d = json.loads(path.read_text())
                assert d["binary_sha256"] == expected[r["engine"]]
            receipt["executables"] = expected
            if part == "fixed":
                by_file = {
                    f"outputs/{r['engine']}/{r['stage']}/{r['receptor']}_{r['compound']}_{r['seed']}": r
                    for r in pools
                }
                with tarfile.open(HERE / "baseline_replay.tar.xz") as tar:
                    meta = [m for m in tar if m.name.endswith(".json")]
                    assert len(meta) == 75
                    from hashlib import sha256

                    for m in meta:
                        key = m.name[:-5]
                        d = json.load(tar.extractfile(m))
                        r = by_file[key]
                        digest = sha256(
                            tar.extractfile(key + ".pdbqt").read()
                        ).hexdigest()
                        assert (
                            d["valid"]
                            and r["output_sha256"] == d["output_sha256"] == digest
                        )
                        assert d["binary_sha256"] == expected[r["engine"]]
                    receipt["reexecuted_baseline_pools"] = len(meta)
            old.put(out / "verification.json", receipt)
            pairs = old.seed_directions(out, out)
            old.grouped_metrics(out, pairs)
        finally:
            verify.SOURCE = oldsource
            evaluate.cells = oldcells


def reconcile(write, candidate_sha):
    for part in PARTS:
        with tempfile.TemporaryDirectory() as t:
            output = HERE / part if write else Path(t)
            analyze(part, output, candidate_sha)
            if not write:
                for path in output.iterdir():
                    assert (
                        path.read_bytes() == (HERE / part / path.name).read_bytes()
                    ), path.name


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="action", required=True)
    for name in ("candidate", "controls", "pack"):
        q = sub.add_parser(name)
        q.add_argument("work", type=lambda v: Path(v).resolve())
        if name != "pack":
            q.add_argument("binary", type=lambda v: Path(v).resolve())
        if name == "candidate":
            q.add_argument("stage", choices=("nominal", "default", "extension"))
            q.add_argument("--jobs", type=int, default=1)
        if name == "controls":
            q.add_argument("role", choices=run.ENGINES[:-1])
        if name == "pack":
            q.add_argument("candidate_sha")
    q = sub.add_parser("verify")
    q.add_argument("candidate_sha")
    q.add_argument("--write", action="store_true")
    args = vars(p.parse_args())
    {"candidate": candidate, "controls": controls, "pack": pack, "verify": reconcile}[
        args.pop("action")
    ](**args)
