"""Prospective four-arm calibration; full child CPU accounting and archived outputs."""

import argparse
import itertools
import json
import math
import os
import re
import shutil
import statistics
import subprocess
import sys
import tarfile
import time
from pathlib import Path

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"cost"))
from run import digest, pose_errors, save

ARMS = ("official","parent","production","halton")
IDENTITY = dict(official="1eadadbc14e0f442620610062e2d09072a59d8c87a9817be3b99d39dd0e7a20e",
                parent="0c1f72d4c2ddae5a0372baaa582bf38c92032527e6128a49ab14dc049427886b",
                production="7e4628dbde385430af9ba56dd80c9c3384fa75744018517c350cc10f0f985615",
                halton="e91675e145b7a9e1488fa062033d29a60bc17c7b7f5eae9742b19d658d036d1c")
CAPS = dict(official=(2000,40000,180000),parent=(4000,80000,360000),production=(8000,160000,650000),
            halton=(8000,160000,650000))
CONFIRM = (671117,671129)


class Study:
    def __init__(self, inputs, binaries, out):
        self.inputs, self.out, self.binaries = inputs.resolve(),out.resolve(),binaries
        self.raw = self.out/"raw"
        self.raw.mkdir(parents=True,exist_ok=False)
        reference_path = inputs/"4LRH-reference.json"
        self.ref = json.loads(reference_path.read_text())
        affinity = sorted(os.sched_getaffinity(0))
        os.sched_setaffinity(0,{affinity[-1]})
        self.rows = []
        hashes = {a:digest(p) for a,p in binaries.items()}
        assert hashes==IDENTITY
        self.meta = dict(allowed_cpus=affinity,pinned_cpu=affinity[-1],host_exclusive=False,binary_sha256=hashes,
                inputs={p.name:digest(p) for p in (reference_path,inputs/"4LRH-ligand.pdbqt",
                inputs/"4LRH-receptor.pdbqt")},runs=self.rows)

    def measure(self,phase,arm,seed,cap,rep):
        name = f"{len(self.rows):02d}-{phase}-{arm}-{seed}-{cap}-{rep}"
        argv = ["--receptor","4LRH-receptor.pdbqt","--ligand","4LRH-ligand.pdbqt",
                "--center_x","6.427656","--center_y","21.756937","--center_z","2.222313",
                "--size_x","26","--size_y","26","--size_z","26","--cpu","1","--exhaustiveness","3",
                "--num_modes","9","--energy_range","100","--seed",str(seed),"--max_evals",str(cap)]
        if arm in ("production","halton"):
            argv.append("--search_counters")
        if arm=="halton":
            argv.extend(["--absolute_starts","halton"])
        log = self.raw/(name+".log")
        pool = self.raw/(name+".pdbqt")
        with log.open("wb") as stream:
            begin=time.perf_counter()
            proc=subprocess.Popen([self.binaries[arm],*argv,"--out",pool],cwd=self.inputs,stdout=stream,stderr=subprocess.STDOUT)
            _,status,usage=os.wait4(proc.pid,0)
            wall=time.perf_counter()-begin
            proc.returncode=os.waitstatus_to_exitcode(status)
        content=log.read_text()
        counters={}
        for k in ("hunt_evals","second_evals","explicit_evals","hunt_calls","second_calls","explicit_calls"):
            matches=re.findall(r"\b"+k+r"=(\d+)",content)
            counters[k]=sum(map(int,matches)) if matches else None
        r = dict(phase=phase,arm=arm,seed=seed,cap=cap,repeat=rep,argv=argv+["--out",pool.name],
                 log=log.name,log_sha256=digest(log),pose_sha256=digest(pool) if pool.exists() else None,
                 cpu_s=usage.ru_utime+usage.ru_stime,user_s=usage.ru_utime,system_s=usage.ru_stime,
                 wall_s=wall,peak_rss_kib=usage.ru_maxrss,exit_code=proc.returncode,counters=counters,
                 rmsd_A=pose_errors(pool,self.ref) if pool.exists() else [])
        self.rows.append(r)
        save(self.out/"runs.json",self.meta)
        print(name,round(r["cpu_s"],4),flush=True)
        return r

    @staticmethod
    def complete(rows):
        return (bool(rows) and all(r["exit_code"]==0 and len(r["rmsd_A"])>0 for r in rows)
                and len({r["pose_sha256"] for r in rows})==1)

    def train(self):
        for rep in range(2):
            for step in range(3):
                level=step if rep==0 else 2-step
                order=ARMS[step:]+ARMS[:step]
                for a in order if rep==0 else order[::-1]:
                    self.measure("train",a,671087,CAPS[a][level],rep)
        centers={a:[] for a in ARMS}
        ok=True
        for a in ARMS:
            for cap in CAPS[a]:
                g=[r for r in self.rows if r["arm"]==a and r["cap"]==cap]
                ok &= self.complete(g)
                centers[a].append(statistics.median(r["cpu_s"] for r in g))
            x=centers[a]
            ok &= x[0]<x[1]<x[2]
        low=max(v[0] for v in centers.values())
        high=min(v[-1] for v in centers.values())
        result=dict(training_medians_s=centers,interval_s=[low,high],eligible=ok and low<high)
        if result["eligible"]:
            target=math.sqrt(low*high)
            caps,slopes={},{}
            for a in ARMS:
                t=centers[a]
                j=0 if target<=t[1] else 1
                caps_a=CAPS[a]
                slope=(t[j+1]-t[j])/(caps_a[j+1]-caps_a[j])
                slopes[a]=slope
                caps[a]=round(caps_a[j]+(target-t[j])/slope)
            result.update(target_cpu_s=target,pilot_caps=caps,local_slope_s_per_eval=slopes)
        save(self.out/"training.json",result)
        return result

    def pilot(self,training):
        target=training["target_cpu_s"]
        caps={}
        records={}
        ok=True
        for a in ARMS[::-1]:
            cap=training["pilot_caps"][a]
            r=self.measure("pilot",a,671107,cap,0)
            ok &= self.complete([r])
            cpu=r["cpu_s"]
            if abs(cpu/target-1)>.05:
                corrected=round(cap+(target-cpu)/training["local_slope_s_per_eval"][a])
                caps[a]=min(CAPS[a][-1],max(CAPS[a][0],corrected))
            else:
                caps[a]=cap
            records[a]=cpu
        result=dict(eligible=ok,target_cpu_s=target,pilot_cpu_s=records,confirmation_caps=caps)
        save(self.out/"pilot.json",result)
        return result

    def confirm(self,pilot):
        out=[]
        for rep in range(3):
            for j,seed in enumerate(CONFIRM if rep%2==0 else CONFIRM[::-1]):
                k=(rep+j)%4
                order=ARMS[k:]+ARMS[:k]
                for a in order if (rep+j)%2==0 else order[::-1]:
                    self.measure("confirm",a,seed,pilot["confirmation_caps"][a],rep)
        for seed in CONFIRM:
            groups={a:[r for r in self.rows if r["phase"]=="confirm" and r["seed"]==seed and r["arm"]==a] for a in ARMS}
            times={a:[r["cpu_s"] for r in group] for a,group in groups.items()}
            spread={a:max(v)/min(v) for a,v in times.items()}
            ratios={a:[v/pilot["target_cpu_s"] for v in vs] for a,vs in times.items()}
            pairs={b+"/"+a:[y/x for x,y in zip(times[a],times[b],strict=True)] for a,b in itertools.combinations(ARMS,2)}
            gates=dict(pools=all(len(g)==3 and self.complete(g) for g in groups.values()),
                    repeat_stability=all(v<=1.25 for v in spread.values()),
                    within_target=all(.8<=x<=1.25 for v in ratios.values() for x in v),
                    all_six_pairs=all(.8<=x<=1.25 for v in pairs.values() for x in v))
            structure={}
            for a,g in groups.items():
                e=g[0]["rmsd_A"]
                structure[a]=dict(n=len(e),top1_A=e[0],best3_A=min(e[:3]),best5_A=min(e[:5]),
                    oracle_A=min(e),regret_A=e[0]-min(e),severe=e[0]>5) if e else dict(n=0)
            out.append(dict(seed=seed,qualified=all(gates.values()),gates=gates,max_min=spread,
                        per_run_over_target=ratios,pairwise_ratios=pairs,structure=structure))
        return out

    def execute(self):
        train=self.train()
        rows=[]
        if train["eligible"]:
            pilot=self.pilot(train)
            if pilot["eligible"]:
                rows=self.confirm(pilot)
        qualified=[r for r in rows if r["qualified"]]
        effects={}
        for a in ARMS[:-1]:
            effects[a]=statistics.mean(r["structure"]["halton"]["top1_A"]-r["structure"][a]["top1_A"]
                          for r in qualified) if qualified else None
        save(self.out/"confirmation.json",dict(planned_seed_pairs=2,executed=len(rows),qualified=len(qualified),
                qualified_mean_delta_Halton_minus_control_A=effects,seeds=rows))
        with tarfile.open(self.out/"raw.tar.xz","w:xz") as archive:
            for p in sorted(self.raw.iterdir()):
                archive.add(p,arcname=p.name)
        shutil.rmtree(self.raw)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("inputs","bins_json","candidate","out"):
        p.add_argument(k,type=Path)
    args=p.parse_args()
    named=json.loads(args.bins_json.read_text())
    binaries={a:Path(named[a]) for a in ("official","parent")}
    binaries.update(production=Path(named["stable"]),halton=args.candidate.resolve())
    Study(args.inputs,binaries,args.out).execute()
