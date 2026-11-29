"""Run/check earlier family fixtures and all original preparation exclusions for the scout."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
sys.path.insert(0, str(BENCH / "search_reconstruction_round"))
import regression_history as history


def transfer(work, binary, output):
    sys.path.insert(0, str(BENCH / "allocation_transfer"))
    import evaluate

    with tarfile.open(BENCH / "allocation_transfer/inputs.tar.xz") as tar:
        tar.extractall(work / "transfer-input", filter="data")
    for panel in ("SIGMAR1", "SIGMAR1_topology", "WDR5"):
        family = panel.split("_")[0]
        fixtures = work / "transfer-input" / panel
        local = work / panel
        dest = output / panel
        if binary:
            subprocess.run(
                [
                    sys.executable,
                    BENCH / "allocation_transfer/transfer_panel.py",
                    family,
                    fixtures,
                    "run",
                    local,
                    "candidate",
                    binary,
                ],
                check=True,
            )
            evaluate.collect(local, dest, ("candidate",))
            for name in ("commands.json", "exclusions.json"):
                shutil.copyfile(local / "candidate" / name, dest / name)
        check = work / (panel + "-check")
        check.mkdir()
        for f in ("cells.csv", "ranks.csv"):
            shutil.copyfile(dest / f, check / f)
        with tarfile.open(dest / "raw.tar.xz") as tar:
            tar.extractall(check / "raw", filter="data")
        command = [
            sys.executable,
            BENCH / "allocation_transfer/verify_poses.py",
            family,
            fixtures,
            check,
        ]
        receipt = json.loads(subprocess.check_output(command))
        if binary:
            (dest / "verification.json").write_text(
                json.dumps(receipt, indent=2) + "\n"
            )
        else:
            assert receipt == json.loads((dest / "verification.json").read_text())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=lambda s: Path(s).resolve())
    parser.add_argument("--binary", type=lambda s: Path(s).resolve())
    parser.add_argument("--transfer-only", action="store_true")
    args = parser.parse_args()
    out = HERE / "scout/disclosed"
    if not args.transfer_only:
        jobs = [(fam, args.work / fam, args.binary, out) for fam in history.FAMILIES]
        with ProcessPoolExecutor(2, max_tasks_per_child=1) as pool:
            list(pool.map(history.handle, jobs))
    transfer(args.work, args.binary, out)


if __name__ == "__main__":
    main()
