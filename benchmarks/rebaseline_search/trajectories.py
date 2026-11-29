"""Run the all-direction native observer and independently read its returned coordinates."""
import argparse
import csv
import shutil
import hashlib
import json
import lzma
import os
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from fixed import HERE, UP, panel
from evaluate import read, references


def observed(job):
    role, binary, work, spec = job
    cohort, _, q, r, _, seed, _ = spec
    key = f"{cohort}-{q['pdb']}-{r['pdb']}-{seed}"
    directory = work / role
    trace = directory / (key + ".trace")
    os.environ["FD_BFGS_TRACE"] = str(trace)
    from fixed import execute_cell
    row, _ = execute_cell((role, binary, directory, spec))
    compressed = directory / (key + ".xz")
    with trace.open("rb") as src, lzma.open(compressed, "wb", preset=3) as dst:
        for block in iter(lambda: src.read(1024 * 1024), b""):
            dst.write(block)
    trace.unlink()
    return dict(row, role=role, artifact=compressed.name,
                trace_sha256=hashlib.sha256(compressed.read_bytes()).hexdigest())


def run(binary, work, out, jobs):
    work, binary = work.resolve(), binary.resolve()
    work.mkdir(parents=True)
    specs = [s for s in panel.panel(work / "fixtures") if s[0] == "reciprocal"]
    tasks = []
    for role in ("preimage", "quenched"):
        (work / role).mkdir()
        tasks.extend((role, binary, work, s) for s in specs)
    with ProcessPoolExecutor(jobs) as pool:
        rows = list(pool.map(observed, tasks))
    import tarfile
    out.mkdir(parents=True)
    # Per-cell lossless shards can also be verified independently.
    for role in ("preimage", "quenched"):
        (out / role).mkdir()
        for file in sorted((work / role).glob("*.xz")):
            shutil.copyfile(file, out / role / file.name)
        with tarfile.open(out / (role + "-cli.tar.xz"), "w:xz") as tar:
            for file in sorted((work / role).iterdir()):
                if file.suffix != ".xz":
                    tar.add(file, arcname=file.name)
    panel.csvfile(out / "runs.csv", rows)
    (out / "binary.sha256").write_text(panel.digest(binary)+"\n")


def analyze(out, persist=False):
    import tarfile
    rows, measures = read(out / "runs.csv"), []
    assert len(rows) == 40
    controls = {role:{r["key"]:r for r in read(HERE / role / "cells.csv")}
                for role in ("preimage","quenched")}
    first = {}
    with tempfile.TemporaryDirectory() as td:
        specs = [s for s in panel.panel(Path(td)) if s[0] == "reciprocal"]
        refs = {}
        for _, root, q, r, _, seed, _ in specs:
            serials = [int(s[6:11]) for s in (root/q["pdb"]/"ligand.pdbqt").read_text().splitlines()
                       if s.startswith(("ATOM  ","HETATM")) and s[77:].strip() not in ("H","HD","HS")]
            order = [serials.index(i) for i in q["serial"]]
            refs[q["pdb"], r["pdb"]] = np.array(references(q,r)), order
        for role in controls:
            with tarfile.open(out / (role+"-cli.tar.xz")) as cli:
                for row in (r for r in rows if r["role"] == role):
                    key = row["key"]
                    native = controls[role][key]
                    for field in ("pool_sha256","status","hunt_evals","second_evals","explicit_evals"):
                        assert native[field] == row[field], (key,field)
                    assert row["status"] == "ok"
                    published = cli.extractfile(key+".pdbqt").read()
                    assert hashlib.sha256(published).hexdigest()==native["pool_sha256"]
                    data = (out / role / row["artifact"]).read_bytes()
                    assert hashlib.sha256(data).hexdigest() == row["trace_sha256"]
                    ref, order = refs[row["query"],row["receiver"]]
                    events = {"hunt":[],"accepted":[],"save":[]}
                    used = {"H":0,"D":0}
                    proposals, returns, saves, traj, last_step = [], [], [], -1, -1
                    for line in lzma.decompress(data).decode().splitlines():
                        f = line.split("\t")
                        event=f[0]
                        if event == "T":
                            traj += 1
                            last_step = -1
                        elif event == "P":
                            assert int(f[1]) == 0
                            proposals.append(f[3])
                        elif event in ("H","D"):
                            step=int(f[1])
                            if event == "H":
                                assert step == last_step + 1
                                last_step=step
                            else:
                                assert step==last_step
                            if step == 0:
                                (returns if event=="H" else saves).append(f[2:])
                            xyz=np.fromstring(f[8],dtype=np.int64,sep=" ").reshape(-1,3)[order]/1000
                            val=float(np.sqrt(np.mean(np.sum((ref-xyz)**2,axis=-1),axis=1)).min())
                            events["hunt" if event=="H" else "save"].append(val)
                            used[event]+=int(f[4])
                        elif event=="A":
                            assert int(f[1])==last_step
                            events["accepted"].append(events["hunt"][-1])
                        else:
                            raise ValueError(event)
                    assert len(proposals)==len(returns)==len(saves)==3==traj+1
                    first[(role,row["query"],row["receiver"],row["seed"])]=(proposals,returns,saves)
                    assert [used["H"],used["D"]]==[int(row["hunt_evals"]),int(row["second_evals"])]
                    values={k+"_"+s:v for k,arr in events.items() for s,v in [
                            ("count",len(arr)),("near",sum(x<=2 for x in arr)),("best",min(arr))]}
                    measures.append(dict(role=role,target=row["target"],query=row["query"],receiver=row["receiver"],
                                         seed=row["seed"],**values,published_best=float(row["best"]),top1=float(row["first"])))
    for _, _, q,r,_,seed,_ in specs:
        assert first["preimage",q["pdb"],r["pdb"],str(seed)]==first["quenched",q["pdb"],r["pdb"],str(seed)]
    if persist:
        panel.csvfile(out / "stages.csv",measures)
    else:
        assert list(csv.DictReader((out/"stages.csv").open()))==[{k:str(v) for k,v in row.items()} for row in measures]
    return measures


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    subs=p.add_subparsers(dest="stage", required=True)
    s=subs.add_parser("run")
    for arg in ("binary","work","out"):
        s.add_argument(arg,type=Path)
    s.add_argument("--jobs", type=int,default=2)
    a=subs.add_parser("analyze")
    a.add_argument("out",type=Path)
    a.add_argument("--write", dest="persist",action="store_true")
    args=vars(p.parse_args())
    {"analyze":analyze,"run":run}[args.pop("stage")](**args)
