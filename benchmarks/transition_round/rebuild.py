"""Build the published transfer candidate from its exact source tree and verify its CLI."""

import argparse
import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
REVISION = "f34157c7e63e9fbf84770ca83ddf762b4853446a"
SRC = "78ff44e97e67dace75b79ed91cc4e4e8f0b311af"
ORIGINAL_SOURCE = "/workspace/scratch/17bd7e5f81c1/search"
BOOST = "/tmp/fastdock-ache-tools/boost"


def digest(data):
    return hashlib.sha256(data).hexdigest()


def build(work, reference, jobs):
    work = work.resolve()
    work.mkdir(parents=True)
    source = work / "source"
    source.mkdir()
    assert (
        subprocess.check_output(
            ["git", "-C", ROOT, "rev-parse", REVISION + ":src"], text=True
        ).strip()
        == SRC
    )
    data = subprocess.check_output(
        ["git", "-C", ROOT, "archive", REVISION, "src", "tools/build.py"]
    )
    subprocess.run(["tar", "xf", "-", "-C", source], input=data, check=True)
    compiler = work / "cxx"
    compiler.write_text(
        "#!/usr/bin/env python3\nimport os,sys\nos.execv('/usr/bin/c++', ['c++',"
        + repr(f"-ffile-prefix-map={source}={ORIGINAL_SOURCE}")
        + "]+sys.argv[1:])\n"
    )
    compiler.chmod(0o755)
    cmd = [
        sys.executable,
        str(source / "tools/build.py"),
        "--boost-prefix",
        BOOST,
        "--cxx",
        str(compiler),
        "--jobs",
        str(jobs),
        "--output-dir",
        str(work / "build"),
    ]
    t = time.monotonic()
    with (work / "build.log").open("wb") as log:
        p = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT)
        _, status, usage = os.wait4(p.pid, 0)
        p.returncode = os.waitstatus_to_exitcode(status)
    assert p.returncode == 0, work / "build.log"
    elapsed = time.monotonic() - t
    binary = work / "build/vina"
    expected = (
        json.loads((HERE / "builds/candidate.json").read_text())
        if reference is None
        else None
    )
    fingerprint = digest(binary.read_bytes())
    assert fingerprint == (
        digest(reference.read_bytes()) if reference else expected["binary_sha256"]
    )
    flags = {}
    for flag in ("--version", "--help", "--help_advanced"):
        flags[flag] = digest(subprocess.check_output([binary, flag]))
        assert flags[flag] == (
            digest(subprocess.check_output([reference, flag]))
            if reference
            else expected["flags"][flag]
        )
    receipt = dict(
        revision=REVISION,
        src_tree=SRC,
        binary_sha256=fingerprint,
        flags=flags,
        command=cmd,
        compiler_sha256=digest(Path("/usr/bin/c++").read_bytes()),
        build_wall_s=elapsed,
        build_cpu_s=usage.ru_stime + usage.ru_utime,
        peak_rss_kib=usage.ru_maxrss,
    )
    (work / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("--reference", type=Path)
    p.add_argument("--jobs", type=int, default=2)
    a = p.parse_args()
    build(a.work, a.reference, a.jobs)
