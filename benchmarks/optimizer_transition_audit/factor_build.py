"""Materialize the source-controlled historical BFGS factorial observer."""

import argparse
import io
import json
import subprocess
import tarfile
from pathlib import Path

from build import REVISIONS, digest, git


def build(work, boost, jobs):
    source = work / "source"
    source.mkdir(parents=True, exist_ok=False)
    rev = REVISIONS[1]
    with tarfile.open(
        fileobj=io.BytesIO(git("archive", rev, "src", "tools/build.py"))
    ) as tar:
        tar.extractall(source, filter="data")
    bfgs = source / "src/lib/bfgs.h"
    s = bfgs.read_text()
    replacements = [
        (
            "#include <cstring>",
            """#include <cstring>
#include <cstdlib>
#include <iostream>
#include <string>
namespace factor_audit {
struct observer {
    bool guard, stop, actual;
    unsigned long non_descent = 0, exhausted = 0, failed_secants = 0, secant_updates = 0;
    bool last_failed = false;
    observer() {
        const char* label = std::getenv("FD_BFGS_FACTOR");
        VINA_CHECK(label);
        const std::string mode(label);
        VINA_CHECK(mode == "legacy" || mode == "guard" || mode == "stop" || mode == "repair" || mode == "actual");
        guard = mode == "guard" || mode == "repair";
        stop = mode == "stop" || mode == "repair";
        actual = mode == "actual";
    }
    ~observer() {
        std::cerr << "FACTOR_COUNTS " << non_descent << ' ' << exhausted << ' ' << failed_secants << ' ' << secant_updates << '\\n';
    }
};
inline observer& state() { static observer data; return data; }
}""",
        ),
        (
            "if (!std::isfinite(pg) || pg >= 0)\n\t\treturn 0;",
            """auto& audit = factor_audit::state();
    audit.last_failed = false;
    if (!std::isfinite(pg) || pg >= 0) {
        ++audit.non_descent;
        if (StrictArmijo || audit.guard) return 0;
    }""",
        ),
        (
            "return 0; // No trial passed the acceptance test.",
            """++audit.exhausted;
    audit.last_failed = true;
    if (StrictArmijo || audit.stop) return 0;
    return audit.actual ? alpha / multiplier : alpha;""",
        ),
        (
            "const fl sy = alpha * yp;",
            """const fl sy = alpha * yp;
            if (factor_audit::state().last_failed) {
                ++factor_audit::state().failed_secants;
                if (!(sy < epsilon_fl)) ++factor_audit::state().secant_updates;
            }""",
        ),
    ]
    for old, new in replacements:
        assert s.count(old) == 1, old
        s = s.replace(old, new)
    bfgs.write_text(s)
    argv = [
        "python",
        str(source / "tools/build.py"),
        "--boost-prefix",
        str(boost),
        "--jobs",
        str(jobs),
        "--output-dir",
        str(work / "bin"),
    ]
    with (work / "build.log").open("w") as f:
        subprocess.run(argv, stdout=f, stderr=subprocess.STDOUT, check=True)
    (work / "factor_build.json").write_text(
        json.dumps(
            {
                "revision": rev,
                "src_tree": git("rev-parse", rev + ":src").decode().strip(),
                "instrumented_bfgs_sha256": digest(bfgs),
                "binary_sha256": digest(work / "bin/vina"),
                "build_log_sha256": digest(work / "build.log"),
                "argv": argv,
            },
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for n in ("work", "boost"):
        p.add_argument(n, type=Path)
    p.add_argument("--jobs", type=int, default=2)
    a = p.parse_args()
    build(a.work.resolve(), a.boost.resolve(), a.jobs)
