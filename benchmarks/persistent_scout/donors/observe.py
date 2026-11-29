"""Add a donor-only stderr probe before linking the existing persistent-scout observer."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build(source, objects, boost, out):
    lib = source / "src/lib"
    native = lib / "monte_carlo.cpp"
    expected = json.loads((HERE.parent / "scout-observer.json").read_text())
    assert digest(native) == expected["native_monte_carlo_sha256"]
    assert digest(objects.parent / "vina") == expected["native_elf"]
    code = native.read_text()
    target = "    trial = population[donors[0]].c;"
    boundary = "    const conf_size size = m.get_size();"
    assert code.count(target) == code.count(boundary) == 1
    code = code.replace(
        target,
        '    std::cerr << "DONOR " << target << " " << donors[0] << " " << donors[1] << " " << donors[2] << "\\n";\n'
        + target,
    )
    code = code.replace(boundary, '    std::cerr << "DONOR worker\\n";\n' + boundary)
    with tempfile.TemporaryDirectory() as d:
        modified = Path(d) / "src/lib"
        modified.mkdir(parents=True)
        for header in lib.glob("*.h"):
            (modified / header.name).symlink_to(header)
        (modified / native.name).write_text(code)
        receipt = json.loads(
            subprocess.check_output(
                [sys.executable, HERE.parent / "observe.py", d, objects, boost, out]
            )
        )
    return dict(
        native_elf=receipt["native_elf"],
        native_source=digest(native),
        observed_elf=receipt["observer_elf"],
        observed_source=receipt["observed_source"],
        candidate_revision="ceb7f9107c9851093098f4f4cd7285e9d3f78eed",
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("source", "objects", "boost", "out"):
        p.add_argument(name, type=lambda x: Path(x).resolve())
    print(json.dumps(build(**vars(p.parse_args())), indent=2))
