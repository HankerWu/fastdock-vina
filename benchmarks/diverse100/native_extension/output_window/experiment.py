"""Run and replay the preregistered 2x2 output-window comparison."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
D = HERE.parents[1]
sys.path.insert(0, str(D))
sys.path.insert(0, str(D.parent / "receptor_linkage/aurora"))
import archive_runs
from evaluate_poses import evaluate_row, write
from pose_probe import mapped_rmsd
import run

STAGES = ("hunt_evals", "second_evals", "explicit_evals")


def selected(tasks):
    cases = {}
    for t in sorted(tasks, key=lambda t:run.digest(t["task_id"].encode())):
        cases.setdefault(t["family"], t)
    if len(cases) != 12:
        raise ValueError("Unexpected sentinel cohort")
    return list(cases.values())


def options(engine, task, flags, configs):
    opts = ["--cpu", "1", "--seed", str(run.PRIMARY_SEED)]
    for field in ("center_x", "center_y", "center_z", "size_x", "size_y", "size_z"):
        opts.extend(["--" + field, task[field]])
    return opts + flags + configs[engine]["flags"]


def fetch_rows(root, regime, tasks, args, protocol, inv, lock, flags):
    records = {}
    for path in root.glob("jobs/*/*/receipt.json"):
        r = json.loads(path.read_text())
        e, t = r["engine"], r["task_id"]
        if e not in args.engines or t not in tasks or r["seed"] != run.PRIMARY_SEED or r["regime"] != regime:
            continue
        task = tasks[t]
        fixed = dict(task_id=t, engine=e, seed=run.PRIMARY_SEED, regime=regime,
                     elf_sha256=args.engines[e]["hash"], source_commit=args.engines[e]["commit"],
                     protocol_sha256=protocol, options=options(e, task, flags, args.engines),
                     timeout_s=900)
        for input_type in ("receptor", "ligand", "reference"):
            fixed[input_type + "_sha256"] = inv[task[input_type]]
        key = run.digest(run.encode(fixed))
        if (key != r["key"] or path.parent.name != key or r["original_freeze"] != lock
                or any(r[k] != v for k,v in fixed.items()) or not run.verify_cache(root,r)):
            raise ValueError("Invalid native receipt " + r["key"])
        if (t,e) in records:
            raise ValueError("Duplicate native receipt")
        records[t,e] = r
    if len(records) != len(tasks) * len(args.engines):
        raise ValueError(f"Incomplete {regime} cache, found {len(records)}")
    return records


def model_blocks(path):
    data = path.read_bytes()
    result = []
    current = []
    for line in data.splitlines(keepends=True):
        current.append(line)
        if line.strip() == b"ENDMDL":
            result.append(b"".join(current))
            current = []
    if current or not result:
        raise ValueError(f"Unexpected PDBQT framing {path}")
    return result


def main(a):
    a.manifest=D / "panel/tasks.csv"
    a.lock=D / "panel/lock.json"
    a.versions=D / "engine_lock.csv"
    a.engine="stable,de"
    a.timeout=900
    all_tasks, lock, inv = run.load(a)
    original_id = a.protocol_id
    a.protocol_id = run.digest(run.encode([original_id, run.sha(HERE / "PROTOCOL.md")]))
    cases = selected(all_tasks)
    tasks = {t["task_id"]:t for t in cases}
    recipes = [
        ("nominal", 100, a.nominal, run.NOMINAL, original_id, False),
        ("nominal", 3, a.out, run.NOMINAL[:-1] + ["3"], a.protocol_id, True),
        ("native", 3, a.native, [], original_id, False),
        ("native", 100, a.out, ["--energy_range","100"], a.protocol_id, True),
    ]
    cells = []
    pairs = []
    ranked = []
    loaded = {}
    for recipe, window, root, flags, protocol, intervene in recipes:
        regime = f"output_window_{recipe}" if intervene else recipe
        if intervene and a.execute:
            jobs = [(task,engine,run.PRIMARY_SEED,regime,flags,lock,inv,a) for task in cases for engine in a.engines]
            with ThreadPoolExecutor(a.workers) as pool:
                list(pool.map(lambda job: run.run_one(*job), jobs))
        records = fetch_rows(root,regime,tasks,a,protocol,inv,lock,flags)
        for (t,e),r in sorted(records.items()):
            cell, modes = evaluate_row(r,tasks[t],a.data,root,mapped_rmsd)
            fields = dict(recipe=recipe, window=window, key=r["key"])
            cells.append(dict(**fields, **cell))
            ranked.extend(dict(**fields, **m) for m in modes)
            loaded[t,e,recipe,window] = (r, root, cell, [m["rmsd_A"] for m in modes])
    for t in tasks:
        for e in a.engines:
            for b in ("nominal","native"):
                small, sr, sc, scores3 = loaded[t,e,b,3]
                large, lr, lc, scores100 = loaded[t,e,b,100]
                row = dict(task_id=t, target=tasks[t]["target"], engine=e, recipe=b,
                           narrow_key=small["key"], wide_key=large["key"],
                           narrow_status=small["status"], wide_status=large["status"])
                if sc["status"] == lc["status"] == "ok":
                    b3 = model_blocks(sr / small["pose"])
                    b100 = model_blocks(lr / large["pose"])
                    k = min(len(b3),len(b100))
                    row.update(modes_3=len(b3), modes_100=len(b100), shared_k=k,
                               byte_prefix=b3 == b100[:len(b3)],
                               all_stage_counts_equal=all(small[s] is not None and small[s] == large[s] for s in STAGES),
                               top1_wide_minus_narrow=lc["top1_A"]-sc["top1_A"],
                               bestK_wide_minus_narrow=min(scores100[:k])-min(scores3[:k]),
                               oracle_wide_minus_narrow=lc["oracle_A"]-sc["oracle_A"])
                pairs.append(row)
    a.results.mkdir(parents=True, exist_ok=True)
    write(a.results/"cells.csv",cells)
    write(a.results/"ranks.csv",ranked)
    write(a.results/"pairs.csv",pairs)
    if a.archive:
        archive_runs.pack(a.out, a.archive)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for field in ("data","bins","nominal","native","out","results"):
        p.add_argument("--"+field,type=Path,required=True)
    p.add_argument("--execute",action="store_true")
    p.add_argument("--workers",type=int,default=2)
    p.add_argument("--archive",type=Path)
    main(p.parse_args())
