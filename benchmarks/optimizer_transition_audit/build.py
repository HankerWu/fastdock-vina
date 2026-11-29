"""Build two pinned, diagnostic-only historical docking executables."""

import argparse
import hashlib
import io
import json
import shutil
import subprocess
import tarfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
REVISIONS = (
    "e7031e9aabc0b31fd371370763bc3810748a4cfa",
    "232643049094dee7fece70498f77f5271d621949",
)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def git(*args):
    return subprocess.check_output(["git", "-C", str(ROOT), *args])


def build(work, boost, jobs):
    assert git(
        "diff", "--name-only", *REVISIONS, "--", "src"
    ).decode().splitlines() == ["src/lib/bfgs.h"]
    work.mkdir(parents=True, exist_ok=False)
    records = []
    for revision in REVISIONS:
        base = work / revision[:7]
        source = base / "source"
        source.mkdir(parents=True)
        with tarfile.open(
            fileobj=io.BytesIO(git("archive", revision, "src", "tools/build.py"))
        ) as tar:
            tar.extractall(source, filter="data")
        mc = source / "src/lib/monte_carlo.cpp"
        before = digest(mc)
        text = mc.read_text()
        for old, new in [
            (
                '#include "trajectory_archive.h"',
                '#include "trajectory_archive.h"\n#include "transition_tape.h"',
            ),
            (
                "VINA_U_FOR(step, global_steps)",
                "transition_audit::tape tape(generator);\n\tVINA_U_FOR(step, global_steps)",
            ),
            (
                "if((max_evals > 0) & (evalcount > max_evals))",
                "if (!tape.active(step, max_evals > 0 && evalcount > max_evals))",
            ),
            (
                "candidate.c = tmp.c;",
                "tape.before_mutation(step, generator);\n\t\tcandidate.c = tmp.c;",
            ),
            (
                "if(step == 0 || metropolis_accept(tmp.e, candidate.e, temperature, generator)) {",
                "tape.before_acceptance(step, generator);\n\t\tconst bool accepted = step == 0 || metropolis_accept(tmp.e, candidate.e, temperature, generator);\n\t\ttape.after_acceptance(generator);\n\t\tif (accepted) {",
            ),
        ]:
            assert text.count(old) == 1, old
            text = text.replace(old, new)
        mc.write_text(text)
        shutil.copyfile(HERE / "tape.h", source / "src/lib/transition_tape.h")
        argv = [
            "python",
            str(source / "tools/build.py"),
            "--boost-prefix",
            str(boost),
            "--output-dir",
            str(base / "bin"),
            "--jobs",
            str(jobs),
        ]
        with (base / "build.log").open("w") as log:
            subprocess.run(argv, stdout=log, stderr=subprocess.STDOUT, check=True)
        records.append(
            {
                "revision": revision,
                "src_tree": git("rev-parse", revision + ":src").decode().strip(),
                "original_mc_sha256": before,
                "instrumented_mc_sha256": digest(mc),
                "tape_header_sha256": digest(HERE / "tape.h"),
                "binary_sha256": digest(base / "bin/vina"),
                "compiler": subprocess.check_output(
                    ["c++", "--version"], text=True
                ).splitlines()[0],
                "argv": argv,
                "log_sha256": digest(base / "build.log"),
            }
        )
    (work / "builds.json").write_text(json.dumps(records, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("work", "boost"):
        p.add_argument(name, type=Path)
    p.add_argument("--jobs", type=int, default=2)
    a = p.parse_args()
    build(a.work.resolve(), a.boost.resolve(), a.jobs)
