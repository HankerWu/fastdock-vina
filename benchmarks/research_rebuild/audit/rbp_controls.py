"""Run the three source-locked stock engines and separately verify passive count observers."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import platform
import re
import sys
from pathlib import Path

import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("repo", "inputs", "bins", "observers", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=2)
    a = parser.parse_args()
    root = a.repo.resolve() / "benchmarks"
    sys.path.insert(0, str(root / "diverse100"))
    from evaluate_poses import models, write
    from run import native, sha

    sources = {r["engine"]: r for r in csv.DictReader((root / "diverse100/engine_lock.csv").open())}
    stock = json.loads(a.bins.read_text())
    counters = json.loads((root / "transition_validation/counters/binaries.json").read_text())
    panel = json.loads((a.inputs / "coords.json").read_text())
    refs = np.asarray(panel["ref_A"])
    if refs.shape != (2, 21, 3):
        raise ValueError("Expected the two frozen RBP4 chemical mappings")
    a.out.mkdir(parents=True, exist_ok=False)
    files = {k: a.inputs.resolve() / k for k in ("receptor.pdbqt", "ligand.pdbqt", "coords.json")}
    box = []
    for axis, val in zip("xyz", panel["center"]):
        box += ["--center_" + axis, str(val), "--size_" + axis, "24"]
    setup = dict(inputs={k: sha(p) for k, p in files.items()}, box=box, machine=platform.machine(),
                 kernel=platform.release(), cpu=next((line.split(":", 1)[1].strip() for line in
                    Path("/proc/cpuinfo").read_text().splitlines() if line.startswith("model name")), ""),
                 jobs=a.jobs)
    (a.out / "setup.json").write_text(json.dumps(setup, indent=2) + "\n")

    def observe(cell):
        engine, seed, budget = cell
        src = sources[engine]
        records, ranks = [], []
        common = ["--cpu", "1", "--seed", str(seed), *box]
        if budget == "e1_cap25000":
            common += ["--exhaustiveness", "1", "--max_evals", "25000"]
        stock_hash = None
        for role in ("stock", "observer"):
            exe = Path(stock[engine]).resolve()
            flags = common.copy()
            expected = src["elf_sha256"]
            if role == "observer":
                if engine == "stable":
                    flags.append("--search_counters")
                else:
                    expected = counters[engine]
                    exe = (a.observers / expected).resolve()
            if sha(exe) != expected:
                raise ValueError(f"Unexpected {role} binary for {engine}")
            ident = f"{engine}-{budget}-{seed}-{role}"
            dest = a.out / ident
            dest.mkdir()
            cmd = [str(exe), "--receptor", str(files["receptor.pdbqt"]), "--ligand",
                   str(files["ligand.pdbqt"]), "--out", "pose.pdbqt", *flags]
            timing = native(cmd, dest, timeout=900)
            result = dest / "pose.pdbqt"
            digest = sha(result) if result.is_file() else None
            ok = digest is not None and not timing["timed_out"] and timing["exit_code"] == 0
            row = dict(engine=engine, seed=seed, regime=budget, role=role, commit=src["commit"],
                       executable_sha256=expected, flags=json.dumps(flags), **timing,
                       valid=ok, pool_sha256=digest, log_sha256=sha(dest / "native.log"))
            if role == "stock":
                stock_hash = digest
                if ok:
                    for rank, energy, coords in models(result, panel["serials"]):
                        squared = np.square(refs - coords).sum(axis=2).mean(axis=1)
                        ranks.append(dict(engine=engine, seed=seed, regime=budget, rank=rank,
                                          score=energy, rmsd_A=float(np.sqrt(squared.min()))))
                    errors = [r["rmsd_A"] for r in ranks]
                    row.update(modes=len(errors), top1_A=errors[0], best3_A=min(errors[:3]),
                               best5_A=min(errors[:5]), oracle_A=min(errors), regret_A=errors[0]-min(errors))
            else:
                log = (dest / "native.log").read_text()
                fields = ("hunt_evals", "second_evals", "explicit_evals")
                counts = [re.findall(r"\b" + f + r"=(\d+)", log) for f in fields]
                searches = 8 if budget == "default" else 1
                row["certified"] = ok and digest == stock_hash and list(map(len, counts)) == [searches, searches, 1]
                if row["certified"]:
                    row.update({f: sum(map(int, vals)) for f, vals in zip(fields, counts)})
                    result.unlink()  # Its exact bytes are archived under the stock run.
            records.append(row)
        return records, ranks

    cells = [(engine, seed, budget) for budget in ("e1_cap25000", "default")
             for seed in (20261129, 20261130) for engine in ("official", "parent", "stable")]
    with ThreadPoolExecutor(max_workers=a.jobs) as pool:
        result = list(pool.map(observe, cells))
    write(a.out / "attempts.csv", [r for records, _ in result for r in records])
    write(a.out / "ranks.csv", [r for _, ranks in result for r in ranks])


if __name__ == "__main__":
    main()
