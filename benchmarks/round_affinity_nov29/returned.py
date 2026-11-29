"""Record the exact underlying native CLI identity and run the all-return ablation."""

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys

import extra
import run

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("binary", type=Path)
    a = p.parse_args()
    reference = json.loads((extra.BENCH / "transition_round/builds.json").read_text())["versions"][
        "preimage"
    ]
    executable = a.binary.resolve(strict=True)
    work = a.work.resolve()
    work.mkdir(exist_ok=True, parents=True)
    wrapper = extra.HERE / "return-both.sh"
    digest = run.digest(executable)
    assert digest == reference["binary_sha256"]
    identity = dict(
        executable=str(executable),
        native_sha256=digest,
        version=subprocess.check_output([executable, "--version"], text=True).strip(),
        source_tree=reference["src_tree"],
        wrapper_sha256=run.digest(wrapper),
        injected_flags=["--separate_hunt_chain"],
    )
    (work / "wrapper_identity.json").write_text(json.dumps(identity, indent=2) + "\n")
    environ = dict(os.environ, FD_PREIMAGE_VINA=str(executable))
    subprocess.run(
        [
            sys.executable,
            str(Path(run.__file__).resolve()),
            str(work),
            "--prepare",
            "--engine",
            "candidate",
            "--binary",
            str(wrapper),
            "--stage",
            "nominal",
            "--jobs",
            "1",
        ],
        check=True,
        env=environ,
    )
