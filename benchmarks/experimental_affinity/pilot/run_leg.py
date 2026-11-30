"""Execute one serialized OpenFE transformation and retain process cost and raw output."""
import argparse
import json
import os
import resource
import shutil
import subprocess
import time
from pathlib import Path


def run_leg(transformation, output):
    executable = shutil.which("openfe")
    if executable is None:
        raise SystemExit("OpenFE 1.8.0 environment required")
    source = transformation.resolve(strict=True)
    output.mkdir()
    relative_source = os.path.relpath(source, output)
    command = [executable, "quickrun", relative_source, "-o", "result.json", "-d", "work"]
    start = time.monotonic()
    with (output / "quickrun.log").open("x") as log:
        process = subprocess.run(command, cwd=output, stdout=log, stderr=subprocess.STDOUT)
    stats = resource.getrusage(resource.RUSAGE_CHILDREN)
    receipt = {"command": ["openfe", *command[1:]], "exit_code": process.returncode,
               "wall_s": time.monotonic() - start, "cpu_user_s": stats.ru_utime,
               "cpu_system_s": stats.ru_stime, "max_rss_kib_linux": stats.ru_maxrss,
               "openmm_cpu_threads": os.environ.get("OPENMM_CPU_THREADS")}
    (output / "process.json").write_text(json.dumps(receipt, indent=2) + "\n")
    raise SystemExit(process.returncode)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("transformation", type=Path)
    p.add_argument("output", type=Path)
    run_leg(**vars(p.parse_args()))
