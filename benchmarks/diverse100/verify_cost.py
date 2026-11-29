"""Independently recompute calibration decisions from archived native receipts and pose/log bytes."""
import csv
import hashlib
import json
from pathlib import Path
import statistics
import tarfile

HERE = Path(__file__).resolve().parent
COST = HERE / "cost"


def digest(data):
    return hashlib.sha256(data).hexdigest()


def check(ok, context):
    if not ok:
        raise ValueError(context)


def main():
    engines = {r["engine"]: r for r in csv.DictReader((HERE / "engine_lock.csv").open())}
    with tarfile.open(COST / "raw.tar.xz") as tar:
        def read(name):
            return tar.extractfile(name).read()
        receipts = {}
        for m in tar.getmembers():
            if m.name.endswith(".json"):
                d = json.loads(read(m.name))
                base = m.name[:-5]
                _, stage, core, case, shot = base.split("/")
                engine, cap = case.rsplit("-", 1)
                check(d["returncode"] == 0 and d["binary_sha256"] == engines[engine]["elf_sha256"], base)
                check(d["core"] == int(core.split("-")[1]) and d["cpu_s"] > 0, base)
                check(digest(read(base+".pdbqt")) == d["pose_sha256"], base)
                check(digest(read(base+".log")) == d["log_sha256"], base)
                cmd = d["command"]
                for name, value in [("--cpu", "1"), ("--max_evals",cap), ("--exhaustiveness","1"),
                                    ("--seed", "771103" if stage=="fit" else "771107")]:
                    check(cmd[cmd.index(name)+1] == value, base)
                check(("--smooth_cutoff" in cmd) == (engine == "smooth"),base)
                receipts[stage, int(core[5:]), engine, int(cap), int(shot)] = d
    seen = set()
    def measure(stage, core, engine, cap):
        keys = [(stage, core, engine, cap, i) for i in range(3)]
        runs = [receipts[k] for k in keys]
        seen.update(keys)
        times = [v["cpu_s"] for v in runs]
        return dict(cap=cap, cpu_s=times, median=statistics.median(times),
                    spread=max(times)/min(times), identical=len({v["pose_sha256"] for v in runs})==1)
    caps = json.loads((COST/"caps.json").read_text())
    validation = json.loads((COST/"confirmation.json").read_text())
    check(set(caps) == set(validation) == set(engines), "profile inventory")
    for engine, fitted in caps.items():
        core = fitted["core"]
        ref = measure("fit",core,"official",24000)
        check(ref == fitted["reference"] and ref["identical"], "discovery reference")
        last = None
        wanted = 24000
        cap = None
        for p in fitted["discovery"]:
            check(wanted == p["cap"] and p == measure("fit",core,engine,wanted), "discovery sequence")
            if not p["identical"]:
                break
            if p["median"] == ref["median"]:
                cap = wanted
                break
            if last and (p["median"]-ref["median"])*(last["median"]-ref["median"]) <= 0:
                cap = round(last["cap"]+(wanted-last["cap"])*(ref["median"]-last["median"])
                            /(p["median"]-last["median"]))
                break
            last = p
            wanted = wanted*2 if p["median"] < ref["median"] else wanted//2
        check(cap is not None or not (3000 <= wanted <= 384000) or not p["identical"],"premature termination")
        check(fitted["cap"] == validation[engine]["cap"] == cap, "frozen allocation")
        if cap is None:
            check(not validation[engine]["matched"], "no allocation")
            continue
        reference = measure("verify",core,"official",24000)
        probe = measure("verify",core,engine,cap)
        ratio = probe["median"]/reference["median"]
        eligible = 0.8 <= ratio <= 1.25 and all(d["spread"]<=1.25 and d["identical"] for d in (reference,probe))
        check(validation[engine] == dict(core=core,cap=cap,probe=probe,reference=reference,
                                         ratio=ratio,matched=eligible),"verification "+engine)
    # Core references exist also on workers with no eligible non-reference engine.
    for core in {v["core"] for v in caps.values()}:
        measure("verify",core,"official",24000)
    check(set(receipts) == seen, "unaccounted runs")
    print(f"{len(receipts)} native receipts and complete pose/log pairs; "
          f"{sum(v['cap'] is not None for v in caps.values())} caps, "
          f"{sum(v['matched'] for v in validation.values())} independently matched profiles.")


if __name__ == "__main__":
    main()
