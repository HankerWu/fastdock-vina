"""Use native immutable cache keys binding the entire extension protocol and input freeze."""
import argparse
import csv
import itertools
from pathlib import Path
import sys
from types import SimpleNamespace

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
import run as native

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--bins",type=Path,required=True)
    args=p.parse_args()
    a=SimpleNamespace(data=args.data.resolve(),out=args.out.resolve(),bins=args.bins,
                      manifest=HERE/"inputs/tasks.csv",lock=HERE/"inputs/freeze.json",versions=HERE.parent/"engine_lock.csv",
                      timeout=900,engine=",".join(row["engine"] for row in native.rows(HERE.parent/"engine_lock.csv")))
    tasks,locked,inventory=native.load(a)
    a.protocol_id=native.digest(native.encode([a.protocol_id,native.sha(HERE/"PROTOCOL.md"),native.sha(HERE/"VALIDATION.md"),locked]))
    a.out.mkdir(parents=True,exist_ok=True)
    for t in tasks:
        for engine in a.engines:
            r=native.run_one(t,engine,410017,"prospective_nominal",native.NOMINAL,locked,inventory,a)
            print(t["task_id"],engine,r["status"],flush=True)

if __name__=="__main__":
    main()
