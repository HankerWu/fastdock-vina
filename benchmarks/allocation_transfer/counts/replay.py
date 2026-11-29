"""Certify per-worker search and final refinement work against each exact new held-out pool."""

import argparse
import csv
import hashlib
import json
import re
import sys
import tarfile
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
TRANSFER = HERE.parent
BENCH = TRANSFER.parent
sys.path.insert(0, str(BENCH / "geometry_comparison/upstream/four_versions"))
from run_panel import execute

PANELS = ("SIGMAR1", "SIGMAR1_topology", "WDR5")
ARMS = ("official", "parent", "stable", "candidate", "de", "blind")
FIELDS = ("hunt_evals", "second_evals", "explicit_evals")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def records(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def table(path, items):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(items[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(items)


def counts(log, workers):
    obs = [re.findall(r"\b" + k + r"=(\d+)", log) for k in FIELDS]
    assert [len(items) for items in obs] == [workers, workers, 1], obs
    return {k: sum(map(int, v)) for k, v in zip(FIELDS, obs)}


def inputs(structural, assay, fixtures):
    for family in PANELS:
        for arm in ARMS:
            folder = structural / family / arm
            cmds = json.loads((folder / "commands.json").read_text())
            for r in records(folder / "cells.csv"):
                key = r["key"]
                assert r["status"] == "ok"
                cmd = list(cmds[key]["argv"])
                for opt, protein, name in (
                    ("--ligand", r["query"], "ligand.pdbqt"),
                    ("--receptor", r["receiver"], "receptor.pdbqt"),
                ):
                    cmd[cmd.index(opt) + 1] = str(fixtures / family / protein / name)
                yield (
                    family,
                    arm,
                    key,
                    r["pool_sha256"],
                    cmd,
                    folder / "raw" / (key + ".log"),
                    folder / "raw" / (key + ".pdbqt"),
                    (folder / "binary.sha256").read_text().strip(),
                    3,
                )
    for arm in ARMS:
        for f in sorted((assay / "outputs" / arm / "nominal").glob("*.json")):
            r = json.loads(f.read_text())
            assert r["valid"]
            cmd = list(r["command"])
            for opt in ("--ligand", "--receptor", "--config"):
                i = cmd.index(opt) + 1
                cmd[i] = str(assay / cmd[i])
            yield (
                "WDR5_affinity",
                arm,
                f.stem,
                r["output_sha256"],
                cmd,
                f.with_suffix(".log"),
                f.with_suffix(".pdbqt"),
                r["binary_sha256"],
                2,
            )


def run(src, assay, fixtures, passive, de, blind, work, out):
    raw = work / "raw"
    raw.mkdir(parents=True, exist_ok=False)
    out.mkdir(parents=True, exist_ok=True)
    known = json.loads(
        (BENCH / "transition_validation/counters/binaries.json").read_text()
    )
    binaries = {
        "official": passive / "official/vina",
        "parent": passive / "parent/vina",
        "de": de,
        "blind": blind,
    }
    hashes = {k: sha(v.read_bytes()) for k, v in binaries.items()}
    assert all(hashes[k] == v for k, v in known.items())
    jobs = list(inputs(src, assay, fixtures))

    def collect(job):
        family, arm, key, native_hash, cmd, old_log, old_pool, native_elf, workers = job
        key = family + "_" + arm + "_" + key
        assert sha(old_pool.read_bytes()) == native_hash
        log = raw / (key + ".log")
        elf = native_elf
        rank_hash = native_hash
        cost = {"cpu_s": "", "wall_s": "", "peak_rss_kib": ""}
        if arm in known or "--search_counters" not in cmd:
            cmd[0] = str(binaries[arm])
            elf = hashes[arm]
            if arm not in known:
                assert native_elf == elf
                cmd.append("--search_counters")
            pose = raw / (key + ".pdbqt")
            cmd[cmd.index("--out") + 1] = str(pose)
            cost = execute(cmd, log, 300)
            assert cost["status"] == "ok"
            rank_hash = sha(pose.read_bytes())
            assert rank_hash == native_hash, (key, rank_hash, native_hash)
            method = "passive_upstream" if arm in known else "same_binary_replay"
        else:
            log.write_bytes(old_log.read_bytes())
            method = "native_log"
        (raw / (key + ".argv.json")).write_text(json.dumps(cmd) + "\n")
        return dict(
            panel=family,
            arm=arm,
            key=key,
            workers=workers,
            method=method,
            native_elf_sha256=native_elf,
            count_elf_sha256=elf,
            native_pool_sha256=native_hash,
            count_pool_sha256=rank_hash,
            **counts(log.read_text(), workers),
            observer_cpu_s=cost["cpu_s"],
            observer_wall_s=cost["wall_s"],
            observer_peak_kib=cost["peak_rss_kib"],
        )

    with ThreadPoolExecutor(2) as pool:
        evidence = list(pool.map(collect, jobs))
    table(out / "cells.csv", evidence)
    table(out / "summary.csv", summary(evidence))
    with tarfile.open(out / "raw.tar.xz", "w:xz") as archive:
        for f in sorted(raw.iterdir()):
            archive.add(f, arcname=f.name)


def summary(data):
    by = defaultdict(list)
    for r in data:
        by[r["panel"], r["arm"]].append(r)
    return [
        dict(
            panel=k,
            arm=a,
            n=len(group),
            **{f: sum(int(r[f]) for r in group) for f in FIELDS},
        )
        for (k, a), group in sorted(by.items())
    ]


def check():
    data = records(HERE / "cells.csv")
    native = {}
    for fam in PANELS:
        f = TRANSFER / fam
        with tarfile.open(f / "raw.tar.xz") as tar:
            for r in records(f / "cells.csv"):
                k = fam + "_" + r["arm"] + "_" + r["key"]
                pool = tar.extractfile(r["key"] + ".pdbqt").read()
                assert sha(pool) == r["pool_sha256"]
                native[k] = (
                    r["pool_sha256"],
                    tar.extractfile(r["key"] + ".log").read(),
                    json.loads((f / "binaries.json").read_text())[r["arm"]],
                )
    with tarfile.open(TRANSFER / "assay/raw.tar.xz") as tar:
        for r in records(TRANSFER / "assay/runs.csv"):
            arm = r["engine"]
            stem = f"6E1Y_{r['compound']}_{r['seed']}"
            dest = f"outputs/{arm}/nominal/{stem}"
            assert r["output_sha256"] == sha(tar.extractfile(dest + ".pdbqt").read())
            native["WDR5_affinity_" + arm + "_" + stem] = (
                r["output_sha256"],
                tar.extractfile(dest + ".log").read(),
                json.load(tar.extractfile(dest + ".json"))["binary_sha256"],
            )
    assert len(data) == len(native) == len({r["key"] for r in data})
    known = json.loads(
        (BENCH / "transition_validation/counters/binaries.json").read_text()
    )
    with tarfile.open(HERE / "raw.tar.xz") as tar:
        for r in data:
            k = r["key"]
            native_sha, stock_log, elf = native[k]
            assert (
                native_sha == r["native_pool_sha256"] == r["count_pool_sha256"]
                and elf == r["native_elf_sha256"]
            )
            log = tar.extractfile(k + ".log").read()
            cmd = json.load(tar.extractfile(k + ".argv.json"))
            assert int(cmd[cmd.index("--exhaustiveness") + 1]) == int(r["workers"])
            if r["method"] == "native_log":
                assert log == stock_log and "--search_counters" in cmd
            else:
                assert sha(tar.extractfile(k + ".pdbqt").read()) == native_sha
            if r["method"] == "passive_upstream":
                assert known[r["arm"]] == r["count_elf_sha256"]
            else:
                assert r["native_elf_sha256"] == r["count_elf_sha256"]
            assert counts(log.decode(), int(r["workers"])) == {
                f: int(r[f]) for f in FIELDS
            }
    assert [{k: str(v) for k, v in r.items()} for r in summary(data)] == records(
        HERE / "summary.csv"
    )
    print(f"Verified all {len(data)} pool-linked stage counts.")


def from_archives(passive, de, blind, work, out):
    """Rehydrate published native pools, command arguments and prepared graphs."""
    data_root = work / "native"
    structural = data_root / "structures"
    fixtures = data_root / "fixtures"
    assay = data_root / "assay"
    data_root.mkdir(parents=True, exist_ok=False)
    with tarfile.open(TRANSFER / "inputs.tar.xz") as tar:
        tar.extractall(fixtures, filter="data")
    with tarfile.open(TRANSFER / "assay/raw.tar.xz") as tar:
        tar.extractall(assay, filter="data")
    for family in PANELS:
        base = TRANSFER / family
        rows = records(base / "cells.csv")
        commands = json.loads((base / "commands.json").read_text())
        hashes = json.loads((base / "binaries.json").read_text())
        with tarfile.open(base / "raw.tar.xz") as tar:
            for arm in ARMS:
                folder = structural / family / arm
                raw = folder / "raw"
                raw.mkdir(parents=True)
                selected = [r for r in rows if r["arm"] == arm]
                table(folder / "cells.csv", selected)
                (folder / "commands.json").write_text(
                    json.dumps({r["key"]: commands[r["key"]] for r in selected})
                )
                (folder / "binary.sha256").write_text(hashes[arm] + "\n")
                for r in selected:
                    for ext in (".pdbqt", ".log"):
                        name = r["key"] + ext
                        (raw / name).write_bytes(tar.extractfile(name).read())
    run(structural, assay, fixtures, passive, de, blind, work, out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="action", required=True)
    rr = sub.add_parser("run")
    for a in ("src", "assay", "fixtures", "passive", "de", "blind", "work", "out"):
        rr.add_argument(a, type=lambda s: Path(s).resolve())
    replay = sub.add_parser("replay")
    for a in ("passive", "de", "blind", "work", "out"):
        replay.add_argument(a, type=lambda s: Path(s).resolve())
    sub.add_parser("check")
    a = vars(p.parse_args())
    action = a.pop("action")
    if action == "run":
        run(**a)
    elif action == "replay":
        from_archives(**a)
    else:
        check()
