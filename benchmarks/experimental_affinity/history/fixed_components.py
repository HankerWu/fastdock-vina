"""Read native Vina terms at saved coordinates. No search, fitting or minimization."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import re
import subprocess
import tempfile
from pathlib import Path

import numpy as np

WEIGHTS = dict(gauss1=-0.035579, gauss2=-0.005156, repulsion=0.840245,
               hydrophobic=-0.035069, hydrogen=-0.587439)
STABLE = "7e4628dbde385430af9ba56dd80c9c3384fa75744018517c350cc10f0f985615"
ARMS = ("official","parent","stable","halton")
LIGANDS = ("aminopterin","folic_acid","methotrexate","pemetrexed")
COLUMNS = ("Estimated Free Energy of Binding", "Final Intermolecular Energy",
           "Final Total Internal Energy", "Torsional Free Energy", "Unbound System's Energy")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def run(study, exe, out):
    if sha(exe.read_bytes()) != STABLE:
        raise ValueError("Unexpected scorer ELF")
    out.mkdir(parents=True, exist_ok=True)
    scores, logs = [], []
    receptor = study / "inputs/4LRH-receptor.pdbqt"
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)
        (tmp/receptor.name).write_bytes(receptor.read_bytes())
        for arm in ARMS:
            for lig in LIGANDS:
                prefix = f"affinity.4LRH_{lig}.{arm}.89513"
                raw = (study/f"raw/{prefix}.pdbqt").read_bytes()
                published = json.loads((study/f"raw/{prefix}.json").read_text())
                if sha(raw) != published["pose_sha256"]:
                    raise ValueError(prefix)
                pose = raw.split(b"ENDMDL",1)[0].split(b"\n",1)[1]
                (tmp/"pose.pdbqt").write_bytes(pose)
                argv = published["argv"]
                keys = ["--"+key+"_"+axis for key in ("center","size") for axis in "xyz"]
                fixed = [v for key in keys for v in (key,argv[argv.index(key)+1])]
                entry = dict(arm=arm, ligand=lig, seed=89513, pool_sha256=sha(raw), pose_sha256=sha(pose))
                for term in ("all", *WEIGHTS):
                    args = ["--receptor",receptor.name,"--ligand","pose.pdbqt","--score_only",
                            "--cpu","1","--seed","89513",*fixed]
                    if term != "all":
                        for name,value in WEIGHTS.items():
                            args.extend(["--weight_"+name, str(value if term == name else 0.)])
                    job = subprocess.run([exe,*args],cwd=tmp,text=True,capture_output=True)
                    logs.append(dict(case=prefix,term=term,argv=args,status=job.returncode,
                                     stdout=job.stdout,stderr=job.stderr))
                    (out/"fixed_logs.json.gz").write_bytes(gzip.compress(json.dumps(logs).encode(),mtime=0))
                    job.check_returncode()
                    vals = [float(re.search(re.escape(label)+r"\s*:\s*([-\d.]+)",job.stdout).group(1))
                            for label in COLUMNS]
                    if term == "all":
                        entry.update(zip(("score","inter","intra","tors","unbound"),vals))
                    else:
                        entry[term] = vals[1]  # intermolecular energy with one native term enabled
                entry["interaction_closure_residual"] = entry["inter"]-sum(entry[t] for t in WEIGHTS)
                scores.append(entry)
    buf = io.StringIO(newline="")
    w = csv.DictWriter(buf,fieldnames=scores[0].keys(),lineterminator="\n")
    w.writeheader()
    w.writerows(scores)
    (out/"fixed_scores.csv").write_text(buf.getvalue())
    stats = {}
    for arm in ARMS:
        x = np.array([[r[t] for t in WEIGHTS] for r in scores if r["arm"]==arm])
        s = np.linalg.svd(x-x.mean(axis=0),compute_uv=False)
        stats[arm] = dict(ligands=4,terms=5,rank=int(sum(s>1e-8)),singular_values=s.tolist())
    info = dict(receptor_sha256=sha(receptor.read_bytes()),scorer_elf=STABLE,processes=len(logs),
                coordinate_source="first model of each arm, 4LRH, seed 89513",
                rank_definition="Within-arm column-centered reported weighted intermolecular terms, native units.",
                per_arm=stats,max_abs_closure=max(abs(r["interaction_closure_residual"]) for r in scores))
    (out/"fixed_summary.json").write_text(json.dumps(info,indent=2)+"\n")


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("study","stable_elf","output"):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    run(a.study.resolve(),a.stable_elf.resolve(),a.output.resolve())
