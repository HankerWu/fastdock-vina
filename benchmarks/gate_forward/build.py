"""Export the production source, then instrument a one-hunt crossover and a frozen bank runner."""
import argparse
from pathlib import Path
import subprocess
import sys
import tarfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "bfgs_source_replay"))
from instrument import edit, instrument

REV = "1c672a8e2ce12c7a16e20172a3315ea5a19c23d8"


def prepare(out):
    out.mkdir(parents=True, exist_ok=False)
    with subprocess.Popen(["git", "-C", HERE.parents[1], "archive", REV, "src", "tools/build.py"],
                          stdout=subprocess.PIPE) as process:
        with tarfile.open(fileobj=process.stdout, mode="r|") as archive:
            archive.extractall(out, filter="data")
        if process.wait():
            raise RuntimeError("Source export failed")
    instrument(out)
    mc = out / "src/lib/monte_carlo.cpp"
    trace = out / "src/lib/bfgs_trace.h"
    edit(trace, "unsigned steps, const char* path", "unsigned steps, const char* path, fl spacing")
    edit(trace, "local(m, p, ig, pose, cap, cost);", "local(m, p, ig, pose, cap, cost, nullptr, 0, spacing);")
    edit(mc, "    int evalcount = 0;", """    // Restricted to one worker and the three registered trajectories.
    static unsigned next_trajectory = 0;
    const unsigned trajectory = next_trajectory++;
    VINA_CHECK(trajectory < 3);
    const bool current = std::getenv("FD_GATE_CURRENT") != nullptr;
    int swap_steps[3] = {-1, -1, -1};
    if (const char* text = std::getenv("FD_GATE_SWAP")) {
        std::istringstream steps(text);
        for (int& index : swap_steps) VINA_CHECK(bool(steps >> index));
        steps >> std::ws;
        VINA_CHECK(steps.eof());
    }
    int evalcount = 0;""")
    edit(mc, "local_steps, path);", "local_steps, path, current ? hunt_grid_spacing : 0);")
    edit(mc, "nullptr, 0, hunt_grid_spacing);",
         "nullptr, 0, (current != (int(step) == swap_steps[trajectory])) ? hunt_grid_spacing : 0);")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--boost", type=Path)
    p.add_argument("--jobs", type=int, default=2)
    a = p.parse_args()
    out = a.out.resolve()
    prepare(out)
    if a.boost:
        subprocess.run([sys.executable, str(out / "tools/build.py"), "--boost-prefix",
                        str(a.boost.resolve()), "--output-dir", str(out / "build"),
                        "--jobs", str(a.jobs)], check=True)
