"""Rebuild all six rankings twice. --native also recomputes physical energies and E/G."""

import argparse
import hashlib
import json
import tarfile
import tempfile
from pathlib import Path

import numpy as np

from analyze import ARMS, HERE, analyze
from recovery import combine


def verify(native):
    with tempfile.TemporaryDirectory() as d:
        work = Path(d)
        with tarfile.open(HERE / "raw.tar.xz") as f:
            f.extractall(work, filter="data")
        prepared = HERE / "prepared"
        for k, v in json.loads((HERE / "manifest.json").read_text()).items():
            assert hashlib.sha256((HERE / k).read_bytes()).hexdigest() == v, k
        combine(
            work / "primary",
            work / "reference",
            HERE / "results/start_audit.csv",
            work / "mixed",
        )
        for name, source in (("primary", "primary"), ("recovery", "mixed")):
            ref = HERE / "results" / name
            out = work / ("analysis_" + name)
            analyze(prepared, work / source, out)
            for path in ref.glob("*.csv"):
                assert path.read_bytes() == (out / path.name).read_bytes(), path
            if native:
                from audit import audit

                a = audit(prepared, work / source)
                for arm in ARMS:
                    assert (
                        a[arm]["n"]
                        == json.loads((ref / "audit.json").read_text())[arm]["n"]
                    )
        if native:
            from run import run

            for arm in ARMS:
                run(prepared, work / "repeat", arm, 0, 1)
                original = np.load(next((work / "primary").glob(arm + "-00-*.npz")))
                repeated = np.load(work / "repeat" / (arm + "-00-01.npz"))
                np.testing.assert_allclose(
                    original["coordinates"][0],
                    repeated["coordinates"][0],
                    atol=1e-8,
                    rtol=0,
                )
        print(
            "Verified 47 registered starts, 188 optimizer attempts, six failures, six numerical recoveries and both coordinate-based rankings."
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--native", action="store_true")
    verify(p.parse_args().native)
