"""Quench retained blind starts on the original ligand graph and score the endpoints at U=0."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time

STABLE = "7e4628dbde385430af9ba56dd80c9c3384fa75744018517c350cc10f0f985615"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def execute(cmd, log):
    clock = time.monotonic()
    with log.open("w") as out:
        p = subprocess.Popen(list(map(str, cmd)), stdout=out, stderr=subprocess.STDOUT)
        _, status, usage = os.wait4(p.pid, 0)
        p.returncode = os.waitstatus_to_exitcode(status)
    return dict(command=list(map(str,cmd)), executable_sha256=sha(Path(cmd[0])), returncode=p.returncode,
                wall_s=time.monotonic()-clock, cpu_s=usage.ru_utime+usage.ru_stime,
                peak_rss_kib=usage.ru_maxrss, log_sha256=sha(log))


def dump(path, data):
    path.write_text(json.dumps(data, indent=2)+'\n')


def run(args):
    if sha(args.stable) != STABLE:
        raise ValueError("Stable ELF identity mismatch")
    freeze = json.loads((args.study/"freeze.json").read_text())
    for task in freeze["tasks"]:
        folder = args.work / task["task_id"]
        receptor, ligand = [args.study/"inputs"/task[k] for k in ("receptor","ligand")]
        for k, path in (("receptor",receptor),("ligand",ligand)):
            if sha(path) != freeze["sha256"]["inputs/"+task[k]]:
                raise ValueError(path)
        topology = folder/"topology.log"
        meta = execute([args.probes/"topology", ligand], topology)
        if meta["returncode"]:
            raise RuntimeError(topology)
        bonds = folder/"bonds.txt"
        bonds.write_text(''.join(' '.join(line.split()[1:3])+'\n' for line in topology.read_text().splitlines() if line.startswith("bond ")))
        if not bonds.stat().st_size:
            raise ValueError("Missing ligand topology")
        dump(folder/"topology.json", meta)
        box = [str(task[k+"_"+a]) for k in ("center","size") for a in "xyz"]
        flags = [v for k in ("center","size") for a in "xyz" for v in ("--"+k+"_"+a,str(task[k+"_"+a]))]
        for seed in (410017,410029):
            for arm in ("anchor","uniform"):
                path = folder / str(seed) / arm
                rows, files, ids = [], [], []
                count = json.loads((path/"generation.json").read_text())["retained"]
                for i in range(count):
                    start = path/f"start-{i}.pdbqt"
                    out = path/f"end-{i}.pdbqt"
                    record = execute([args.stable,"--local_only","--ligand",start,"--ligand_bonds",bonds,
                                      "--receptor",receptor,"--seed",str(seed),"--cpu","1",*flags,"--out",out],
                                     path/f"local-{i}.log")
                    record.update(index=i,start_sha256=sha(start),score=None,
                                  end_sha256=sha(out) if out.is_file() else None)
                    rows.append(record)
                    if record["returncode"] == 0 and out.is_file():
                        ids.append(i)
                        files.append(out)
                if files:
                    log = path/"score.log"
                    score_run = execute([args.probes/"score","vina",receptor,ligand,*box,*files],log)
                    dump(path/"score_process.json",score_run)
                    if score_run["returncode"]:
                        raise RuntimeError(log)
                    for line in log.read_text().splitlines():
                        words = line.split()
                        if words and words[0]=="POSE":
                            rows[ids[int(words[1])]]["score"] = float(words[2])
                dump(path/"native.json", rows)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("study", "work", "stable", "probes"):
        p.add_argument(key, type=Path)
    run(p.parse_args())
