"""Rerun the frozen four-source FOLR1 default/nominal experiment."""
import argparse
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo", type=Path)
    p.add_argument("work", type=Path, help="Empty directory, or resume matching receipts")
    p.add_argument("bin_dir", type=Path, help="Three reference ELFs, named by SHA-256")
    p.add_argument("candidate", type=Path, help="Rebuilt research ELF")
    p.add_argument("--jobs", type=int, default=4)
    a = p.parse_args()
    plan = json.loads((HERE / "protocol.json").read_text())
    sys.path.insert(0, str(a.repo.resolve() / "benchmarks/research_rebuild/native"))
    from archive import unpack
    from run import launch, sha

    work = a.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    (work / "raw").mkdir(exist_ok=True)
    # Only the locked five input PDBQTs enter fresh jobs. Restore their source
    # archive into a sibling directory so no old receipt suppresses a fresh run.
    if not (work / "inputs").exists():
        source = work / "original"
        unpack(source, a.repo.resolve() / "benchmarks/research_rebuild/native/raw")
        (work / "inputs").mkdir()
        for name in plan["inputs"]:
            (work / "inputs" / name).write_bytes((source / "inputs" / name).read_bytes())
    for name, expected in plan["inputs"].items():
        if sha(work / "inputs" / name) != expected:
            raise ValueError(name)
    binaries = {arm: (a.candidate if arm == "halton" else a.bin_dir / identity["elf"]).resolve()
                for arm, identity in plan["arms"].items()}
    hashes = {arm: sha(path) for arm, path in binaries.items()}
    if any(hashes[arm] != identity["elf"] for arm, identity in plan["arms"].items()):
        raise ValueError("ELF identity differs from protocol")
    from run import panel_run
    if [panel_run.NOMINAL[0], "2", *panel_run.NOMINAL[2:]] != plan["nominal"]:
        raise ValueError("Budget changed")
    box = [str(value) for kind in ("center", "size")
           for axis, number in zip("xyz", plan[kind]) for value in ("--" + kind + "_" + axis, number)]
    jobs = []
    for arm in plan["arms"]:
        for compound in plan["compounds"]:
            task = dict(assay="Wibowo_direct_ITC", target="FOLR1", endpoint="Kd", compound=compound,
                        receptor="4LRH-receptor.pdbqt", ligand=compound + ".pdbqt", task_id="4LRH_" + compound)
            for seed in plan["seeds"]:
                for regime in ("native", "affinity"):
                    jobs.append((regime, task, arm, seed, box))
    # Start longer upstream defaults first. Legacy "affinity" is the nominal recipe.
    with ThreadPoolExecutor(a.jobs) as pool:
        list(pool.map(lambda job: launch(job, work, binaries, hashes, plan["timeout_s"]), jobs))


if __name__ == "__main__":
    main()
