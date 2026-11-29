"""Apply the fixed family preparation denominators to this candidate's raw blind poses."""

import argparse
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "search_reconstruction_round"))
import regression_history as history

OUT = HERE / "disclosed"


def families(work, binary):
    jobs = [(fam, work / fam, binary, OUT) for fam in history.FAMILIES]
    with ProcessPoolExecutor(2, max_tasks_per_child=1) as workers:
        list(workers.map(history.handle, jobs))


def summarize(out):
    # Include candidate's actual fixed reciprocal cells in the nine-target grouping.
    history.HERE = HERE
    history.summarize(out, OUT)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=("run", "summarize", "verify"))
    p.add_argument("paths", nargs="*", type=lambda x: Path(x).resolve())
    a = p.parse_args()
    if a.mode == "run":
        families(*a.paths)
    elif a.mode == "summarize":
        summarize(OUT / "comparison")
    else:
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            families(work, None)
            summarize(work / "comparison")
            for f in (work / "comparison").iterdir():
                assert f.read_bytes() == (OUT / "comparison" / f.name).read_bytes()
