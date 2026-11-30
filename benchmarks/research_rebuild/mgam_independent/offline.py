"""Exercise original published entry points with Python network connections denied."""

import argparse
import importlib.metadata
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

WRAPPER = """
import runpy,sys
def offline(event,args):
    if event in ('socket.connect','socket.getaddrinfo','socket.gethostbyname'):
        raise RuntimeError('offline audit attempted '+event)
sys.addaudithook(offline)
sys.argv=sys.argv[1:]
runpy.run_path(sys.argv[0],run_name='__main__')
"""


def verify(mgam):
    def run(script, *args):
        subprocess.run(
            [
                sys.executable,
                "-c",
                WRAPPER,
                str(mgam / script),
                *(str(x) for x in args),
            ],
            check=True,
        )

    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp)
        sealed = base / "sealed"
        scoring = base / "scoring"
        rebuilt = base / "rebuilt"
        run("seal.py", "unpack", sealed)
        run("evaluate.py", sealed, scoring)
        tables = sorted(p.name for p in scoring.glob("*.csv"))
        assert tables == sorted(p.name for p in (mgam / "results").glob("*.csv"))
        assert all(
            (scoring / t).read_bytes() == (mgam / "results" / t).read_bytes()
            for t in tables
        )
        shutil.copytree(sealed / "cache", rebuilt / "cache")
        run("prepare_inputs.py", rebuilt)
        expected = json.loads((sealed / "freeze.json").read_text())
        actual = json.loads((rebuilt / "freeze.json").read_text())
        names = sorted(expected["sha256"])
        bad = [n for n in names if actual["sha256"].get(n) != expected["sha256"][n]]
        assert not bad and actual == expected, (
            "Offline preparation differs from the declared fixture"
        )
        return dict(
            check="Python connect and DNS disabled",
            matching_table_bytes=tables,
            source_objects=len(names),
            changed_preparation_files=bad,
            full_freeze_equal=actual == expected,
            python=sys.version.split()[0],
            versions={
                p: importlib.metadata.version(p)
                for p in ("numpy", "scipy", "pandas", "gemmi", "rdkit", "meeko")
            },
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mgam", type=Path)
    a = p.parse_args()
    print(json.dumps(verify(a.mgam.resolve()), indent=2))
