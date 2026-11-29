"""Certify passive upstream E/G telemetry against each original CLI pose-pool hash."""
import argparse
import collections
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import re
import sys
import tarfile

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))
from analyze import dataset, read, csvfile
from run_panel import panel, digest, execute

FIELDS = ("hunt_evals", "second_evals", "explicit_evals")


def jobs(work):
    specs = list(panel(work / "fixtures"))
    with tarfile.open(HERE / "external/inputs.tar.xz") as arc:
        arc.extractall(work / "prospective", filter="data")
    rows = [r for r in dataset() if r["arm"] in ("official", "parent") and r["status"] == "ok"]
    for r in rows:
        p, group, q, rx = (r[k] for k in ("panel", "cohort", "query", "receiver"))
        if p == "prospective":
            base = work / p / r["target"]
            center = json.loads((base / rx / "metadata.json").read_text())["center"]
        else:
            kind = "cognate" if group == "cognate" else "reciprocal"
            case = next(s for s in specs if s[0] == kind and s[2]["pdb"] == q and s[3]["pdb"] == rx)
            base, center = case[1], case[3]["center"]
        key = p + "-" + r["key"]
        raw = work / "raw"
        args = ["--ligand", str(base / q / "ligand.pdbqt"), "--receptor", str(base / rx / "receptor.pdbqt"),
                "--out", str(raw / (key+".pdbqt")), "--cpu", "1", "--seed", r["seed"]]
        for axis, x in zip("xyz", center):
            args.extend(["--size_"+axis, "24", "--center_"+axis, str(x)])
        if r["cap"]:
            args.extend(["--exhaustiveness", "3", "--max_evals", r["cap"], "--num_modes", "9",
                         "--energy_range", "100", "--spacing", "0.375"])
        yield key, r, args


def trial(job):
    build, work, key, base, args = job
    binary = build / base["arm"] / "vina"
    log = work / "raw" / (key+".log")
    cmd = [str(binary), *args]
    log.with_suffix(".argv.json").write_text(json.dumps(cmd, indent=2)+"\n")
    measurement = execute(cmd, log, 900 if base["cohort"] == "default" else 180)
    out = log.with_suffix(".pdbqt")
    md = digest(out) if out.exists() else ""
    same = measurement["status"] == "ok" and md == base["pool_sha256"]
    counts = counts_from_log(log.read_text(), base["cap"]) if same else {}
    return dict(panel=base["panel"], key=key, arm=base["arm"], cap=base["cap"], stock_hash=base["pool_sha256"],
                observer_hash=md, certified=same, **measurement, **{k:counts.get(k) for k in FIELDS})


def counts_from_log(log, cap):
    matches = [re.findall(r"\b"+f+r"=(\d+)", log) for f in FIELDS]
    assert [len(v) for v in matches] == ([3, 3, 1] if cap else [8, 8, 1])
    return {k:sum(map(int,v)) for k,v in zip(FIELDS,matches)}


def run(build, work, out, workers):
    (work / "raw").mkdir(parents=True, exist_ok=False)
    out.mkdir(parents=True, exist_ok=True)
    pending = sorted(jobs(work), key=lambda j: (j[1]["cohort"]!="default", j[0]))
    with ThreadPoolExecutor(workers) as pool:
        rows = list(pool.map(trial, [(build,work,*j) for j in pending]))
    csvfile(out/"certified.csv",rows)
    with tarfile.open(out/"raw.tar.xz","w:xz") as arc:
        for f in sorted((work/"raw").iterdir()):
            arc.add(f,arcname=f.name)
    bins = {r:digest(build/r/"vina") for r in ("official","parent")}
    (out/"binaries.json").write_text(json.dumps(bins,indent=2)+"\n")
    check(out)


def check(out):
    expect = {r["panel"]+"-"+r["key"]:r for r in dataset()
              if r["arm"] in ("official","parent") and r["status"]=="ok"}
    rows = read(out/"certified.csv")
    assert len(expect)==len(rows)==len({r["key"] for r in rows})
    with tarfile.open(out/"raw.tar.xz") as arc:
        import hashlib
        for r in rows:
            key = r["key"]
            assert r["stock_hash"] == expect[key]["pool_sha256"]
            if r["status"]=="ok":
                md = hashlib.sha256(arc.extractfile(key+".pdbqt").read()).hexdigest()
                assert md == r["observer_hash"]
            assert (r["certified"]=="True") == (r["status"]=="ok" and r["observer_hash"]==r["stock_hash"])
            if r["certified"]=="True":
                c = counts_from_log(arc.extractfile(key+".log").read().decode(),r["cap"])
                assert all(c[k] == int(r[k]) for k in FIELDS)
            else:
                assert all(not r[k] for k in FIELDS)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="action",required=True)
    rr=sub.add_parser("run")
    for k in ("build","work","out"):
        rr.add_argument(k,type=lambda v:Path(v).resolve())
    rr.add_argument("--workers",type=int,default=3)
    sub.add_parser("check").add_argument("out",type=Path)
    kw=vars(p.parse_args())
    {"run":run,"check":check}[kw.pop("action")](**kw)
