"""Build a clean candidate or converse checkout with normalized source debug/assert paths."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys
import time

p = argparse.ArgumentParser(description=__doc__)
for name in ("source", "output", "boost", "record"):
    p.add_argument(name, type=Path)
args = p.parse_args()
source, output, boost, record = [v.resolve() for v in vars(args).values()]
output.mkdir(parents=True, exist_ok=False)
wrapper = output / "compiler"
wrapper.write_text(
    "#!/bin/sh\nexec c++ "
    + shlex.quote(f"-ffile-prefix-map={source}=/fastdock/source")
    + ' "$@"\n'
)
wrapper.chmod(0o755)
cmd = [
    sys.executable,
    str(source / "tools/build.py"),
    "--jobs",
    "2",
    "--cxx",
    str(wrapper),
    "--boost-prefix",
    str(boost),
    "--output-dir",
    str(output),
]
start = time.monotonic()
with record.with_suffix(".log").open("w") as log:
    pr = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT)
    _, status, ru = os.wait4(pr.pid, 0)
    pr.returncode = os.waitstatus_to_exitcode(status)
wall = time.monotonic() - start
if pr.returncode:
    raise SystemExit(pr.returncode)
binary = output / "vina"


def git(*arg):
    return subprocess.check_output(["git", "-C", source, *arg], text=True).strip()


assert not git("status", "--porcelain", "--untracked-files=no")
record.write_text(
    json.dumps(
        dict(
            command=cmd,
            revision=git("rev-parse", "HEAD"),
            src_tree=git("rev-parse", "HEAD:src"),
            compiler=subprocess.check_output(
                ["c++", "--version"], text=True
            ).splitlines()[0],
            cpu_s=ru.ru_utime + ru.ru_stime,
            wall_s=wall,
            peak_rss_kib=ru.ru_maxrss,
            binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),
            version=subprocess.check_output([binary, "--version"], text=True).strip(),
        ),
        indent=2,
    )
    + "\n"
)
