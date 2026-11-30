"""Complete only unobserved native tasks from provision-failed shards on a separately labelled host."""
import argparse
import csv
import gzip
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("repo", "merged", "work"):
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--jobs", type=int, default=9)
    args = p.parse_args()
    d = args.repo.resolve() / "benchmarks/diverse100"
    sys.path.insert(0, str(d / "native_extension/hosted"))
    import hosted
    from run import sha

    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    smoke = work / "smoke_check"
    smoke.mkdir(exist_ok=True)
    a, tasks, lock, inv, stock = hosted.prepare(work)
    a.host.update(provider="local_extension", instance="research_rebuild_22_26",
                  workers=args.jobs, producer_checkpoint="17fceb801a578d7d6cdfe5103bdd03c081263f80")
    hosted.smoke(a, tasks, lock, inv, stock, smoke, work, args.jobs)
    a.out = work / "new"
    task_by_id = {t["task_id"]: t for t in tasks}
    plans = []
    for h in ("425a72fcef96889a3864ae91ef9587197596c9f66dc63c4f3cefea918b4c5d9e",
              "93686409778e9978b7119d796ca35fcf14f7ca2efc5c75e2b2426c21177bee76"):
        path = args.merged / "stock" / ("plan-" + h[:16] + ".json")
        if sha(path) != h:
            raise ValueError("Wrong native scientific plan")
        plans.extend(json.loads(path.read_text()))
    with gzip.open(args.merged / "inventory.csv.gz", "rt") as f:
        inventory = list(csv.DictReader(f))
    if len(plans) != len(inventory) or len(plans) != 3542:
        raise ValueError("Incomplete inventory")
    todo = []
    for i, (plan, r) in enumerate(zip(plans, inventory)):
        task, engine, seed, regime, extra = plan
        if (task, engine, seed, regime, extra) != (r["task_id"], r["engine"], int(r["seed"]), "native", []):
            raise ValueError("Inventory ordering differs from the frozen native schedule")
        if i % 32 in (22, 26) and r["status"] == "pending":
            todo.append(dict(shard=i%32, task=task, engine=engine, seed=seed, key=r["key"]))
    if len(todo) != 170 or len({j["key"] for j in todo}) != len(todo):
        raise ValueError("Unexpected missing support in the 29-shard snapshot")
    (work / "plan.json").write_text(json.dumps(todo, indent=2) + "\n")

    def execute(job):
        r = hosted.native(a, task_by_id[job["task"]], job["engine"], job["seed"], lock, inv)
        if r["key"] != job["key"]:
            raise ValueError("Result does not match its registered native key")
        return r["status"]

    with ThreadPoolExecutor(max_workers=args.jobs) as workers:
        for i, status in enumerate(workers.map(execute, todo), 1):
            print(i, len(todo), status, flush=True)


if __name__ == "__main__":
    main()
