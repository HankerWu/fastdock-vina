"""Build the existing hunt observer with a first-scout-action probe in a disposable source tree."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("source", "objects", "boost", "out"):
        parser.add_argument(name, type=lambda s: Path(s).resolve())
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        src = Path(temp) / "src/lib"
        src.mkdir(parents=True)
        native = args.source / "src/lib/monte_carlo.cpp"
        for h in native.parent.glob("*.h"):
            os.symlink(h, src / h.name)
        code = native.read_text().replace(
            "(void)random_int(1, population_size - 1, generator);",
            "const unsigned alternate = random_int(1, population_size - 1, generator);",
        )
        key = "            mutate_conf(trial.c, m, settings.mutation_amplitude, generator,"
        assert code.count(key) == 1
        code = code.replace(
            key,
            """            if (step == population_size) {
                rng copy = generator;
                const int action = random_int(0, int(trial.c.ligands.front().torsions.size()) + 1, copy);
                std::cerr << "Scout first trial alternate=" << alternate
                          << " action=" << action << " rng_next=" << copy() << std::endl;
            }
"""
            + key,
        )
        assert "const fl draw = random_fl(0, 1, generator);" in code
        code = code.replace(
            "const fl draw = random_fl(0, 1, generator);",
            """const fl draw = random_fl(0, 1, generator);
                if (step == population_size)
                    std::cerr << std::setprecision(17) << "Scout first acceptance=" << draw << std::endl;""",
        )
        (src / native.name).write_text(code)
        cmd = [
            sys.executable,
            HERE.parent / "exploration_allocation/observer_build.py",
            "de",
            src.parents[1],
            args.objects,
            args.boost,
            args.out,
        ]
        receipt = json.loads(subprocess.check_output(cmd))
        receipt["native_monte_carlo_sha256"] = hashlib.sha256(
            native.read_bytes()
        ).hexdigest()
        print(json.dumps(receipt, indent=2))


if __name__ == "__main__":
    main()
