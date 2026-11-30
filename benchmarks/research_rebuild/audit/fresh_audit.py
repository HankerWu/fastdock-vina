"""Verify fresh 4-source native raw receipts, modes and affinity medians without the main reducer."""
import argparse
import csv
from collections import Counter, defaultdict
from decimal import Decimal
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from statistics import median

import numpy as np
import pandas as pd
from scipy.stats import kendalltau, spearmanr


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def inspect(repo, work):
    bench = repo / "benchmarks"
    native = bench / "research_rebuild/native"
    old = {r["engine"]:r["elf_sha256"] for r in csv.DictReader((bench/"diverse100/engine_lock.csv").open())}
    candidate = json.loads((native/"build.json").read_text())["candidate_elf_sha256"]
    old.update(halton=candidate, iid=candidate)
    ref_results = pd.read_csv(native/"results/ranks.csv.gz").set_index(["regime","task_id","engine","seed","rank"])
    from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles
    scaffold_by_input = {}
    scores = defaultdict(list)
    done = set()
    maximum = 0.
    outcomes = Counter()
    for path in sorted((work/"raw").glob("*.json")):
        r = json.loads(path.read_text())
        task, seed, arm, regime = r["task"],r["seed"],r["arm"],r["regime"]
        key = regime,task["task_id"],arm,seed
        outcomes[regime,r["status"]] += 1
        pose = path.with_suffix(".pdbqt")
        if old[arm] != r["binary_sha256"] or digest(path.with_suffix(".log")) != r["log_sha256"]:
            raise ValueError(f"Wrong executable or log at {path}")
        args = r["argv"]
        if arm in ("halton", "iid"):
            if args[args.index("--absolute_starts")+1] != arm:
                raise ValueError(f"Missing active policy at {path}")
        elif "--absolute_starts" in args:
            raise ValueError(f"Unexpected policy in stock at {path}")
        for file, h in r["inputs"].items():
            if digest(work/"inputs"/file) != h:
                raise ValueError(f"Input hash mismatch {file}")
        if r["status"] != "ok":
            if pose.exists() and digest(pose) != r["pose_sha256"]:
                raise ValueError(f"Unexpected partial PDBQT at {path}")
            continue
        if digest(pose) != r["pose_sha256"] or r["exit_code"] != 0:
            raise ValueError(f"Incorrect success or coordinate hash at {path}")
        lines = pose.read_text().splitlines()
        if lines[-1] != "ENDMDL":
            raise ValueError(f"Partial final model {path}")
        if regime == "affinity":
            start = next(line for line in lines if line.startswith("REMARK VINA RESULT"))
            energy = Decimal(start.split()[3])
            obs = task.get("observations", [dict(Kd_nM=task.get("value_nM"),pH="",protocol_group="primary")])
            scaffold = task.get("scaffold", "")
            if task["target"] == "FOLR1":
                ligand = work / "inputs" / task["ligand"]
                if ligand not in scaffold_by_input:
                    smiles = next(line.split()[2] for line in ligand.read_text().splitlines()
                                  if line.startswith("REMARK SMILES ") and not line.startswith("REMARK SMILES IDX"))
                    scaffold_by_input[ligand] = MurckoScaffoldSmiles(smiles)
                scaffold = scaffold_by_input[ligand]
            for o in obs:
                strat = (task["target"],task["assay"],task["endpoint"],str(o["pH"]),o["protocol_group"],task["task_id"][:4],arm)
                scores[strat,task["compound"],Decimal(str(o["Kd_nM"])),scaffold].append((seed,energy))
            continue
        ref = json.loads((work/"inputs"/task["reference"]).read_text())
        maps = np.array(ref["references"])
        rank = 0
        for line in lines:
            if line.startswith("MODEL "):
                rank += 1
                atoms = {}
            elif line.startswith("REMARK VINA RESULT"):
                score = float(line.split()[3])
            elif line.startswith(("ATOM  ","HETATM")):
                atoms[int(line[6:11])] = [float(line[i:i+8]) for i in (30,38,46)]
            elif line=="ENDMDL":
                xyz = np.array([atoms[k] for k in ref["serials"]])
                # Frobenius distance per allowed chemical graph mapping in the fixed receptor frame.
                value = min(np.linalg.norm(xyz-m) for m in maps) / np.sqrt(len(xyz))
                ident = (*key,rank)
                prior = ref_results.loc[ident]
                maximum = max(maximum,abs(prior.rmsd_A-value))
                if prior.score != score or ident in done:
                    raise ValueError(f"Score or rank mismatch {ident}")
                done.add(ident)
    if done != set(ref_results.index) or maximum>1e-10:
        raise ValueError("Missing or discrepant raw structural error")
    grouped = defaultdict(list)
    for (stratum,compound,v,scaffold),pairs in scores.items():
        if len(pairs) != 2 or len({s for s,_ in pairs})!=2:
            raise ValueError("Duplicate or missing seed")
        mean = median(e for _,e in pairs)
        grouped["assay", stratum, ""].append((compound,v,mean))
        grouped["scaffold", stratum, scaffold].append((compound,v,mean))
    published = list(csv.DictReader((native/"results/affinity_assays.csv").open()))
    checked = 0
    for r in published:
        strat = tuple(r[s] for s in ("target","assay","endpoint","pH","method","receptor","engine"))
        g = grouped[r["level"],strat,r["scaffold"]]
        if len(g) != int(r["n"]):
            raise ValueError(f"Wrong stratum size for {strat}")
        folds = [(b[2]-a[2]) for a,b in combinations(sorted(g,key=lambda z:z[1]),2) if b[1] >= a[1]*3]
        correct = sum(1 if delta>0 else .5 if delta==0 else 0 for delta in folds)
        if correct != float(r["correct_3x"]) or len(folds)!=int(r["pairs_3x"]):
            raise ValueError(f"Direction disagreement {strat}")
        if r["rho"]:
            measurements = [float(t[1]) for t in g]
            energies = [float(t[2]) for t in g]
            if abs(float(r["rho"])-spearmanr(measurements, energies).statistic)>1e-12 or abs(float(r["tau_b"])-kendalltau(measurements,energies).statistic)>1e-12:
                raise ValueError(f"Rank disagreement {strat}")
        checked += 1
    return dict(receipts=sum(outcomes.values()), native_outcomes={"/".join(k):v for k,v in sorted(outcomes.items())},
                structural_modes=len(done), maximum_RMSD_difference_A=maximum, affinity_compound_strata=len(scores),
                assay_and_scaffold_grades=checked)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("repo","work","output"):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    a.output.write_text(json.dumps(inspect(a.repo,a.work),indent=2)+"\n")
