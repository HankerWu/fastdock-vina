"""Run the frozen four-condition experiment or replay published poses and zinc distances."""
import argparse
import itertools
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parents[1] / "receptor_linkage/aurora"))
import run as native
from evaluate_poses import models, references, evaluate_row, write
from pose_probe import mapped_rmsd


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=("run", "evaluate"))
    p.add_argument("--data", type=Path, required=True)
    p.add_argument("--jobs", dest="out", type=Path, required=True)
    p.add_argument("--bins", type=Path)
    p.add_argument("--results", type=Path)
    a = p.parse_args()
    a.out = a.out.resolve()
    a.data = a.data.resolve()
    a.out.mkdir(exist_ok=True, parents=True)
    a.manifest, a.lock, a.versions = HERE/"tasks.csv", HERE/"freeze.json", HERE.parent/"engine_lock.csv"
    names = [r["engine"] for r in native.rows(a.versions)]
    a.engine = ",".join(names)
    a.timeout = 900
    lock = json.loads(a.lock.read_bytes())
    tasks = native.rows(a.manifest)
    inv = native.input_inventory(tasks, a.data)
    if inv != lock["inputs"] or native.sha(a.manifest) != lock["manifest_sha256"]:
        raise ValueError("Frozen case mismatch")
    protocol = native.digest(native.encode([lock["protocol_sha256"], lock["metrics_sha256"],
                                            native.sha(HERE/"PROTOCOL.md"), native.sha(a.lock)]))
    if a.action == "run":
        if a.bins is None:
            p.error("--bins is required for execution")
        tasks, locked, inv = native.load(a)
        a.protocol_id = protocol
        for t, name, seed in itertools.product(tasks, names, [410017, 410029]):
            native.run_one(t, name, seed, "neutron_nominal", native.NOMINAL, locked, inv, a)
        return
    if a.results is None:
        p.error("--results is required for evaluation")
    prep = json.loads((HERE/"preparation.json").read_bytes())
    registry = {e["engine"]: e for e in native.rows(a.versions)}
    by_id = {t["task_id"]: t for t in tasks}
    cells, ranks, seen = [], [], set()
    for path in sorted(a.out.glob("jobs/*/*/receipt.json")):
        r = json.loads(path.read_bytes())
        t = by_id[r["task_id"]]
        key = (t["task_id"], r["engine"], r["seed"])
        if (key in seen or path.parent.name != r["key"] or r["original_freeze"] != native.sha(a.lock)
            or r["protocol_sha256"] != protocol or not native.verify_cache(a.out, r)
            or any(r[k+"_sha256"] != inv[t[k]] for k in ("receptor","ligand","reference"))
            or r["elf_sha256"] != registry[r["engine"]]["elf_sha256"]
            or r["source_commit"] != registry[r["engine"]]["commit"]):
            raise ValueError("Receipt identity mismatch")
        seen.add(key)
        c, modes = evaluate_row(r,t,a.data,a.out,mapped_rmsd)
        if r["status"] == "ok":
            serials, _ = references(a.data/t["reference"])
            first = next(models(a.out/r["pose"],serials))[2]
            atom = first[serials.index(prep["n1_serial"])]
            c["n1_to_zn_A"] = float(np.linalg.norm(atom-prep["receivers"][t["receiver"]]["zn"]))
        cells.append(c)
        ranks.extend(modes)
    if seen != set(itertools.product(by_id,names,[410017,410029])):
        raise ValueError("Incomplete or unexpected schedule")
    a.results.mkdir(parents=True,exist_ok=True)
    write(a.results/"cells.csv",cells)
    write(a.results/"ranks.csv",ranks)


if __name__ == "__main__":
    main()
