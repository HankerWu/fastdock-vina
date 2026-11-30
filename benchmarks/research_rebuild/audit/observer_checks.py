"""Independently authenticate the four counter shards, their allocation and eight stock-matched controls."""
import argparse
from collections import Counter
import json
from pathlib import Path
import sys
import tempfile


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for n in ("repo","artifacts","output"):
        p.add_argument(n,type=Path)
    args = p.parse_args()
    d = args.repo.resolve() / "benchmarks/diverse100/native_extension/hosted_counters"
    sys.path.insert(0,str(d))
    import observe
    import archive_runs

    with tempfile.TemporaryDirectory() as temp:
        work = Path(temp)
        _, obs, tasks, lock, inv, stock, known, plan = observe.observations_setup(work)
        out = []
        seen = set()
        for i in range(4):
            orig = args.artifacts / f"diverse100-observer-{i}-46241437576-1"
            controls = json.loads((orig/"controls.json").read_text())
            shard = json.loads((orig/"shard.json").read_text())
            host = shard["host"]
            if host != controls["host"] or (host["provider"],host["commit"],host["run_id"],host["run_attempt"]) != (
                "github_actions","171182670568eda259b9d0e65033aa69fc1337b3","46241437576","1"):
                raise ValueError("Wrong producing host/source")
            allocated = {r[:3] for r in plan if r[3]==i}
            actual = set()
            counts = Counter()
            grouped = {}
            for group in ("controls","observations"):
                root = work / f"{i}-{group}"
                archive_runs.restore(root,orig/group)
                receipts = {}
                for f in root.glob("jobs/*/*/receipt.json"):
                    r = json.loads(f.read_text())
                    cell = (r["task_id"],r["engine"],r["seed"])
                    if not observe.authentic(r,obs,tasks[cell[0]],lock,inv,observe.REGIME) or r["host"]!=host:
                        raise ValueError("Observer recipe/host mismatch")
                    if r["key"] in receipts:
                        raise ValueError("Duplicate observer key")
                    receipts[r["key"]] = (r, root/r["log"])
                    if group=="observations":
                        if cell in seen:
                            raise ValueError("Repeated science cell across shards")
                        seen.add(cell); actual.add(cell); counts[r["status"]]+=1
                grouped[group] = receipts
            if actual != allocated-known.keys() or shard["plan_sha256"] != observe.PLAN_HASH or (
                    shard["shard"],shard["planned"],shard["attempted"],shard["previously_certified"],
                    shard["pending"],shard["attempt_status"]) != (i,len(allocated),len(actual),
                    len(allocated & known.keys()),0,dict(counts)):
                raise ValueError(f"Wrong planned science support for shard {i}")
            replicates = grouped["controls"]
            if len(controls["checks"])!=2 or {r["observer_key"] for r in controls["checks"]}!=replicates.keys():
                raise ValueError("Incomplete replicate controls")
            for c in controls["checks"]:
                r,log = replicates[c["observer_key"]]
                cell = (r["task_id"],r["engine"],r["seed"])
                old = stock[cell]; previous = known[cell]
                stages = observe.stage_counts(log)
                if not (c["passed"] and r["status"]==old["status"]=="ok" and c["engine"]==r["engine"]
                        and c["original_stock"]==old["key"] and c["pose"]==r["pose_sha256"]==old["pose_sha256"]
                        and c["counts"]==stages=={k:int(previous[k]) for k in observe.FIELDS}):
                    raise ValueError("Stock coordinate or stage-work mismatch")
            out.append(dict(shard=i,planned=len(allocated), previously_certified=len(allocated & known.keys()),
                            observed=len(actual), observer_status=dict(counts), controls=len(replicates)))
        if seen != {r[:3] for r in plan}-known.keys():
            raise ValueError("Incomplete global observer support")
        args.output.write_text(json.dumps(dict(source_sha=host["commit"],run_id=host["run_id"],
                                              attempt=host["run_attempt"],shards=out),indent=2)+"\n")


if __name__=="__main__":
    main()
