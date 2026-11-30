"""Recompute checks, RMSD and time gates from archived receipts and native outputs."""

import argparse
import hashlib
import json
import math
import statistics
import tarfile
from pathlib import Path


def verify(path, reference_path):
    receipt = json.loads((path/"runs.json").read_text())
    calibration = json.loads((path/"calibration.json").read_text())
    confirmed = json.loads((path/"confirmation.json").read_text())
    assert hashlib.sha256(reference_path.read_bytes()).hexdigest()==receipt["inputs"][reference_path.name]
    reference = json.loads(reference_path.read_text())
    checks = []
    with tarfile.open(path/"raw.tar.xz") as files:
        for r in receipt["runs"]:
            name = r["log"]
            log = files.extractfile(name).read()
            assert hashlib.sha256(log).hexdigest()==r["log_sha256"]
            if r["pose_sha256"] is None:
                assert r["exit_code"] or not r["rmsd_A"]
                continue
            raw = files.extractfile(name[:-4]+".pdbqt").read()
            assert hashlib.sha256(raw).hexdigest()==r["pose_sha256"]
            errors = []
            atoms = {}
            for line in raw.decode().splitlines():
                if line.startswith(("ATOM  ","HETATM")):
                    atoms[int(line[6:11])] = tuple(float(line[i:i+8]) for i in (30,38,46))
                if line.startswith("ENDMDL"):
                    values = [sum(math.dist(atoms[k],v)**2 for k,v in zip(reference["serials"],xyz,strict=True))/
                              len(reference["serials"]) for xyz in reference["references"]]
                    errors.append(math.sqrt(min(values)))
                    atoms={}
            assert len(errors)==len(r["rmsd_A"]) and all(abs(a-b)<1e-10 for a,b in zip(errors,r["rmsd_A"]))
            assert abs(r["cpu_s"]-r["user_s"]-r["system_s"])<1e-12
            checks.append(name)
    groups = {a:[r for r in receipt["runs"] if r["arm"]==a] for a in ("production","halton")}
    center = {a:[statistics.median(r["cpu_s"] for r in data if r["phase"]=="train" and r["cap"]==cap)
                 for cap in (6000,48000)] for a,data in groups.items()}
    target = math.sqrt(max(v[0] for v in center.values())*min(v[1] for v in center.values()))
    assert abs(calibration["target_cpu_s"]-target)<1e-12
    for a,(lo,hi) in center.items():
        assert round(6000+42000*(target-lo)/(hi-lo))==calibration["frozen_caps"][a]
    for item in confirmed["seeds"]:
        batch = [[r for r in data if r["phase"]=="confirm" and r["seed"]==item["seed"]] for data in groups.values()]
        gate = True
        for vals in batch:
            assert len(vals)==3 and all(r["cap"]==calibration["frozen_caps"][r["arm"]] for r in vals)
            times=[r["cpu_s"] for r in vals]
            gate &= len({r["pose_sha256"] for r in vals})==1 and all(r["pose_sha256"] is not None for r in vals)
            gate &= all(r["exit_code"]==0 and len(r["rmsd_A"])>0 for r in vals)
            gate &= max(times)/min(times)<=1.25 and all(.8<=t/target<=1.25 for t in times)
        pairs = zip(batch[0],batch[1],strict=True)
        gate &= all(p["repeat"]==h["repeat"] and .8<=h["cpu_s"]/p["cpu_s"]<=1.25 for p,h in pairs)
        assert gate==item["qualified"]
    assert len(confirmed["seeds"])==2 and confirmed["qualified"]==sum(r["qualified"] for r in confirmed["seeds"])
    return dict(raw_coordinate_pools=len(checks),qualified=confirmed["qualified"],planned=2,verified=True)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("results",type=Path)
    p.add_argument("reference",type=Path)
    a=p.parse_args()
    print(json.dumps(verify(a.results,a.reference),indent=2))
