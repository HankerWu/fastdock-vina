"""Re-use the registered assays, deposited labels, preparations and independent verifiers."""

import argparse
import hashlib
import json
import shutil
import sys
import tarfile
import tempfile
from contextlib import contextmanager
from pathlib import Path

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "reconstruction_controls_round"
sys.path.insert(0, str(PRIOR))
import assay_round as assay
import keap1_assay as keap


def archive(work, part, out):
    out.mkdir(parents=True, exist_ok=True)
    with tarfile.open(out / "candidate.tar.xz", "w:xz") as tar:
        for f in sorted((work / part / "outputs/candidate").rglob("*")):
            if f.is_file():
                tar.add(f, arcname=f.relative_to(work / part))
    if (work / part / "preparation.json").exists():
        shutil.copyfile(work / part / "preparation.json", out / "preparation.json")
    if (work / part / "inputs.json").exists():
        shutil.copyfile(work / part / "inputs.json", out / "inputs.json")


@contextmanager
def prior_controls():
    # Legacy evaluator reads the per-arm historical certification from a shared root.
    with tempfile.TemporaryDirectory() as tmp:
        overlay = Path(tmp)
        (overlay / "rebuild").symlink_to(PRIOR / "rebuild", target_is_directory=True)
        (overlay / "baseline_replay.tar.xz").symlink_to(
            PRIOR / "baseline_replay.tar.xz"
        )
        for part in assay.PARTS:
            (overlay / part).symlink_to(
                HERE / "affinity" / part, target_is_directory=True
            )
        before = assay.HERE
        assay.HERE = overlay
        try:
            yield
        finally:
            assay.HERE = before


def calculate(part, out, sha):
    out.mkdir(exist_ok=True, parents=True)
    if part in assay.PARTS:
        with prior_controls():
            assay.analyze(part, out, sha)
        return
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        with tarfile.open(PRIOR / "keap1/raw.tar.xz") as tar:
            tar.extractall(
                work,
                members=[m for m in tar if not m.name.startswith("outputs/candidate")],
                filter="data",
            )
        assay.old.extract(HERE / "affinity/keap/candidate.tar.xz", work)
        for meta in (work / "outputs/candidate/nominal").glob("*.json"):
            assert json.loads(meta.read_bytes())["binary_sha256"] == sha
        initial = assay.extra.rows(work / "panel.csv")
        facts = {
            x["compound"]: x
            for x in assay.extra.rows(PRIOR / "keap1/primary_source_facts.csv")
        }
        for label, omit in (
            ("seven", ()),
            ("primary", ("9",)),
            ("exact_csv", ("9", "5")),
        ):
            assay.evaluate.write(
                work / "panel.csv",
                [
                    x
                    for x in initial
                    if facts[x["compound"]]["author_number"] not in omit
                ],
            )
            dest = out / label
            dest.mkdir(exist_ok=True)
            keap.analyze(work, dest)


def verify(sha):
    for part in (*assay.PARTS, "keap"):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            calculate(part, out, sha)
            for f in out.rglob("*"):
                if f.is_file():
                    assert (
                        f.read_bytes()
                        == (HERE / "affinity" / part / f.relative_to(out)).read_bytes()
                    ), f.name


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="action", required=True)
    run = sub.add_parser("run")
    run.add_argument("work", type=lambda x: Path(x).resolve())
    run.add_argument("binary", type=lambda x: Path(x).resolve())
    run.add_argument("part", choices=("fixed", "extension", "keap"))
    sub.add_parser("verify")
    a = p.parse_args()
    if a.action == "verify":
        verify((HERE / "fixed/binary.sha256").read_text().strip())
    else:
        sha = hashlib.sha256(a.binary.read_bytes()).hexdigest()
        if a.part == "keap":
            keap.CANDIDATE_SHA = sha
            keap.dock(a.work / "keap", a.binary, "candidate")
        elif a.part == "extension":
            assay.candidate(a.work, a.binary, "extension", 1)
        else:
            for stage in ("nominal", "default"):
                assay.candidate(a.work, a.binary, stage, 1)
        out = HERE / "affinity" / a.part
        archive(a.work, a.part, out)
        calculate(a.part, out, sha)
