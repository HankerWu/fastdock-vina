"""Link only the observed Monte Carlo object to otherwise untouched native objects."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
p = argparse.ArgumentParser(description=__doc__)
p.add_argument("arm", choices=["allocation", "blind", "de", "parent"])
for name in ["source", "objects", "boost", "out"]:
    p.add_argument(name, type=lambda s: Path(s).resolve())
o = p.parse_args()
o.out.mkdir(exist_ok=False, parents=True)
lib = o.source / "src/lib"
src = (
    (lib / "monte_carlo.cpp")
    .read_text()
    .replace(
        '#include "quasi_newton.h"',
        '#include "quasi_newton.h"\n#include "hunt_observer.h"',
    )
)
if o.arm == "parent":
    edits = [
        ("    int evalcount = 0;", "    hunt_observer observed(m);"),
        (
            "quasi_newton_par(m, p, ig, candidate, g, hunt_cap, evalcount);",
            "observed.sample(step, 0, candidate);",
        ),
        (
            "metropolis_accept(tmp.e, candidate.e, temperature, generator)) {",
            "observed.event('A');",
        ),
        ("if(tmp.e < best_e || out.size() < num_saved_mins) {", "observed.event('S');"),
    ]
else:
    edits = [
        ("const conf_size size = m.get_size();", "hunt_observer observed(m);"),
        (
            "minimize(m, pairs, grid, trial, settings.hunt_cap, evaluations, nullptr, 0, settings.hunt_grid_spacing);",
            "observed.sample(step, "
            + ("0" if o.arm == "de" else "epoch_start")
            + ", trial);",
        ),
        ("auto& member = population[target];", "observed.event('A');"),
        (
            "if (member.e < best_hunt || out.size() < settings.num_saved_mins) {",
            "observed.event('S');",
        ),
    ]
for old, extra in edits:
    assert src.count(old) == 1, old
    src = src.replace(old, old + "\n        " + extra)
generated = o.out / "monte_carlo.cpp"
generated.write_text(src)
flags = [
    "c++",
    "-O3",
    "-DNDEBUG",
    "-std=c++14",
    "-pthread",
    "-fvisibility=hidden",
    "-I" + str(lib),
    "-I" + str(o.boost / "include"),
    "-I" + str(HERE),
]
obj = o.out / "monte_carlo.o"
subprocess.run([*flags, "-c", generated, "-o", obj], check=True)
native = sorted(o.objects.glob("*.o"))
assert len(native) == 18
subprocess.run(
    [
        *flags,
        *[obj if f.name == obj.name else f for f in native],
        "-L" + str(o.boost / "lib"),
        "-Wl,-rpath," + str(o.boost / "lib"),
        *[
            "-lboost_" + l
            for l in (
                "system",
                "thread",
                "serialization",
                "filesystem",
                "program_options",
            )
        ],
        "-o",
        o.out / "vina",
    ],
    check=True,
)
digest = lambda path: hashlib.sha256(path.read_bytes()).hexdigest()
print(
    json.dumps(
        dict(
            arm=o.arm,
            original_source=digest(lib / "monte_carlo.cpp"),
            observed_source=digest(generated),
            observer_elf=digest(o.out / "vina"),
            native_elf=digest(o.objects.parent / "vina"),
        ),
        indent=2,
    )
)
