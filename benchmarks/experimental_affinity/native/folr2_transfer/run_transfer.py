"""Run the frozen FOLR2 transfer on the four source-identified search engines."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("repo", "work", "bin_dir", "candidate"):
        p.add_argument(name, type=Path)
    p.add_argument("--jobs", type=int, default=2)
    args = p.parse_args()
    work = args.work.resolve()
    (work / "raw").mkdir(exist_ok=True)
    plan = json.loads((HERE / "protocol.json").read_text())
    sys.path.insert(0, str(args.repo.resolve() / "benchmarks/research_rebuild/native"))
    from run import launch, panel_run, sha
    if [panel_run.NOMINAL[0], "2", *panel_run.NOMINAL[2:]] != plan["budget"]:
        raise ValueError("Budget")
    for file, identity in plan["inputs"].items():
        if sha(work / "inputs" / file) != identity:
            raise ValueError(file)
    for file, key in (("frozen_cells.csv", "cell_snapshot_sha256"), ("cohort_at_freeze.sha256", "cohort_manifest_sha256")):
        if sha(HERE / file) != plan[key]:
            raise ValueError(file)
    bins = {k: (args.candidate if k == "halton" else args.bin_dir / v["elf"]).resolve() for k, v in plan["arms"].items()}
    hashes = {k: sha(v) for k, v in bins.items()}
    if any(v != plan["arms"][k]["elf"] for k, v in hashes.items()):
        raise ValueError("ELF")
    box = [str(v) for k in ("center", "size") for axis, val in zip("xyz", plan[k]) for v in ("--" + k + "_" + axis, val)]
    jobs = []
    for arm in plan["arms"]:
        for compound in plan["compounds"]:
            task = dict(target="FOLR2", assay="Wibowo_direct_ITC", endpoint="Kd", task_id="4KMZ_" + compound,
                        receptor="4KMZ-receptor.pdbqt", ligand=compound + ".pdbqt", compound=compound)
            for seed in plan["seeds"]:
                jobs.append(("affinity", task, arm, seed, box))
    with ThreadPoolExecutor(args.jobs) as pool:
        list(pool.map(lambda job: launch(job, work, bins, hashes, 1200), jobs))


if __name__ == "__main__":
    main()
