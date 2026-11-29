"""Run a new native source through the unmodified published assay definitions."""
import argparse
import sys
import tarfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
sys.path.insert(0, str(BENCH / "round_evaluation"))
from importlib.util import module_from_spec, spec_from_file_location

spec = spec_from_file_location("published_assay_protocol", BENCH / "round_evaluation/affinity.py")
affinity = module_from_spec(spec)
spec.loader.exec_module(affinity)

affinity.HERE = HERE


def archived_inputs(archive, dest):
    dest.mkdir(parents=True, exist_ok=False)
    with tarfile.open(archive) as tar:
        tar.extractall(dest, members=[m for m in tar if "outputs" not in Path(m.name).parts], filter="data")


def run(part, work, binary):
    out = HERE / "affinity" / part
    if part == "wdr":
        sys.path.insert(0, str(BENCH / "allocation_transfer"))
        import wdr_assay
        archived_inputs(wdr_assay.HERE / "assay/raw.tar.xz", work / part)
        wdr_assay.dock(work / part, "candidate", binary)
        affinity.archive(work, part, out)
        check_wdr(out, out)
        return
    old = affinity.PRIOR
    if part == "keap":
        archived_inputs(old / "keap1/raw.tar.xz", work / part)
        affinity.keap.CANDIDATE_SHA = affinity.assay.run.digest(binary)
        affinity.keap.dock(work / part, binary, "candidate")
    elif part == "extension":
        affinity.assay.extra.prepare(work / part)
        affinity.assay.candidate(work, binary, "extension", 1)
    else:
        affinity.assay.run.prepare(work / part)
        for stage in ("nominal", "default"):
            affinity.assay.candidate(work, binary, stage, 2)
    affinity.archive(work, part, out)
    affinity.calculate(part, out, affinity.assay.run.digest(binary))


def check_wdr(archive, out):
    import tempfile
    sys.path.insert(0, str(BENCH / "allocation_transfer"))
    import wdr_assay
    wdr_assay.ARMS = ("candidate",)
    with tempfile.TemporaryDirectory() as d:
        with tarfile.open(archive / "candidate.tar.xz") as tar:
            tar.extractall(d, filter="data")
        wdr_assay.analyze(Path(d), out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    p = sub.add_parser("run")
    p.add_argument("part", choices=("fixed", "extension", "keap", "wdr"))
    p.add_argument("work", type=lambda p: Path(p).resolve())
    p.add_argument("binary", type=lambda p: Path(p).resolve())
    sub.add_parser("verify")
    a = parser.parse_args()
    if a.action == "run":
        run(a.part, a.work, a.binary)
    else:
        import tempfile, json
        sha = json.loads((BENCH / "persistent_scout/scout-build.json").read_text())["binary_sha256"]
        affinity.verify(sha)
        out = HERE / "affinity/wdr"
        with tempfile.TemporaryDirectory() as d:
            check_wdr(out, Path(d))
            for file in Path(d).iterdir():
                assert file.read_bytes() == (out / file.name).read_bytes()
