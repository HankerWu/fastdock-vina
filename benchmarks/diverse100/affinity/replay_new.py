"""Rebuild every new-assay score, pair, stratum and target comparison from hashed native output."""

from pathlib import Path
import argparse
import subprocess
import sys
import tarfile
import tempfile

HERE = Path(__file__).resolve().parent


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--verify",
        action="store_true",
        help="Compare every regenerated table with its published bytes",
    )
    p.add_argument(
        "--out", type=Path, help="Persist regenerated CSVs to this new directory"
    )
    p.add_argument("--root", type=Path, default=HERE.parents[2])
    args = p.parse_args()
    with tempfile.TemporaryDirectory() as work:
        work = Path(work)
        out = args.out or work / "generated"
        out.mkdir(exist_ok=False, parents=True)
        all_sets = []
        for name in ("new_panel", "nuclear_extension"):
            panel = HERE / name
            for cohort in ("basic", "history"):
                src = panel / cohort
                root = work / f"{name}_{cohort}"
                root.mkdir()
                with tarfile.open(src / "raw.tar.xz") as t:
                    t.extractall(root, filter="data")
                dest = out / name / cohort
                subprocess.run(
                    [
                        sys.executable,
                        HERE / "new_panel/panel.py",
                        "analyze",
                        "--root", args.root.resolve(),
                        "--panel",
                        panel,
                        "--out",
                        root,
                        "--results",
                        dest,
                        *(["--history"] if cohort == "history" else []),
                    ],
                    check=True,
                )
                all_sets.append(dest)
                if args.verify:
                    for file in dest.glob("*.csv"):
                        if (src / file.name).read_bytes() != file.read_bytes():
                            raise ValueError(str(file))
        merged = out / "combined"
        subprocess.run(
            [sys.executable, HERE / "aggregate.py", merged, *all_sets], check=True
        )
        if args.verify:
            for file in merged.glob("*.csv"):
                if (HERE / "combined" / file.name).read_bytes() != file.read_bytes():
                    raise ValueError(str(file))


if __name__ == "__main__":
    main()
