"""Validate and summarize every confirmation stratum of the two directly preceding DE/scout cost studies."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import statistics
import tarfile

HERE = Path(__file__).resolve().parent
ROLES = ("official","parent","stable")
PANELS = ("round_evaluation","scout_validation")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repo",type=Path,default=HERE.parents[2])
    p.add_argument("--out",type=Path,default=HERE/"archived_controls.csv")
    args=p.parse_args()
    locks = {r["engine"]:r["elf_sha256"] for r in csv.DictReader((HERE.parent/"engine_lock.csv").open())}
    summary=[]
    for study in PANELS:
        origin=args.repo/"benchmarks"/study/"cost"
        hashes=json.loads((origin/"context.json").read_text())["binary_sha256"]
        if any(locks[r]!=hashes[r] for r in ROLES):
            raise ValueError(f"Archived ELF changed for {study}")
        decisions=json.loads((origin/"confirmation.json").read_text())
        raw=list(csv.DictReader((origin/"cells.csv").open()))
        with tarfile.open(origin/"raw.tar.xz") as archive:
            for direction,seeds in decisions.items():
                for seed,decision in seeds.items():
                    group=[]
                    for role in ROLES:
                        rs=[r for r in raw if r["query"]+"-"+r["receiver"]==direction and r["seed"]==seed and r["arm"]==role]
                        if len(rs)!=3 or any(r["status"]!="ok" for r in rs):
                            raise ValueError(f"Incomplete archived cost cell {study}/{direction}/{seed}/{role}")
                        pools = [hashlib.sha256(archive.extractfile(r["key"]+".pdbqt").read()).hexdigest()
                                 for r in rs]
                        if pools!=[r["pool_sha256"] for r in rs] or len(set(pools))!=1:
                            raise ValueError(f"Changed or unstable pool {study}/{direction}/{seed}/{role}")
                        cpu=[float(r["cpu_s"]) for r in rs]
                        if sorted(cpu)!=sorted(decision["cpu_s"][role]):
                            raise ValueError("Archived CPU mismatch")
                        group.append(dict(study=study,query_receiver=direction,seed=seed,role=role,cap=rs[0]["cap"],
                                          median_cpu_s=statistics.median(cpu),repeat_max_min=max(cpu)/min(cpu),
                                          discovery_target_ratio=decision["target_ratios"][role],top1_A=rs[0]["first"],
                                          oracle_A=rs[0]["best"],pool_sha256=pools[0]))
                    for r in group:
                        r["vs_official_cpu"]=r["median_cpu_s"]/group[0]["median_cpu_s"]
                    matched=all(.8<=r["discovery_target_ratio"]<=1.25 and r["repeat_max_min"]<=1.25
                                and .8<=r["vs_official_cpu"]<=1.25 for r in group)
                    for r in group:
                        r["three_baselines_matched"]=matched
                    summary.extend(group)
    with args.out.open("w") as stream:
        w=csv.DictWriter(stream,fieldnames=summary[0],lineterminator="\n")
        w.writeheader()
        w.writerows(summary)
    matched=[r for r in summary if r["three_baselines_matched"]]
    print(f"{len(summary)//3} historical strata, {len(matched)//3} satisfying the three-baseline gate")
    for r in matched:
        print(r["study"],r["query_receiver"],r["seed"],r["role"],r["median_cpu_s"],r["top1_A"],r["oracle_A"])


if __name__=="__main__":
    main()
