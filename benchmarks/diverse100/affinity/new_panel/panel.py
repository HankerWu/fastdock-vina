"""Freeze, execute or independently summarize the three site-matched assay candidates."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import csv
import importlib.util
import json
from pathlib import Path
import shutil
import sys
import tarfile

HERE = Path(__file__).resolve().parent
RULES = {
    "CHEMBL1010734": ("ADRB2", "2RH1", "CAU"),
    "CHEMBL3782661": ("BRD4", "4QB3", "30M"),
    "CHEMBL1777305": ("HSP90AA1", "3T10", "ACP"),
}
ENGINES = ("official", "parent", "stable")
SEEDS = (410017, 410029)
FLAGS = [
    "--exhaustiveness",
    "2",
    "--max_evals",
    "12000",
    "--num_modes",
    "9",
    "--energy_range",
    "100",
]


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def csvrows(p):
    with p.open() as f:
        return list(csv.DictReader(f))


def save(path, data):
    path.write_text(json.dumps(data, sort_keys=True, indent=2) + "\n")


def freeze(a, root):
    from rdkit import Chem

    sources = root / "benchmarks"
    sys.path.insert(0, str(sources / "kinase_state_affinity/source"))
    from prepare import ligand

    site_file = a.panel / "sites.json"
    rules = json.loads(site_file.read_text()) if site_file.exists() else RULES
    accepted = defaultdict(list)
    exclusions = []
    a.data.mkdir(exist_ok=True, parents=True)
    (a.data / "prepared").mkdir(exist_ok=True)
    labels = a.labels
    for row in csvrows(labels):
        if row["assay"] not in rules:
            continue
        assay = row["assay"]
        target, pdb, component = rules[assay]
        if row["target"] != target:
            raise ValueError("Unexpected assay target")
        receptor_dir = a.structures / "complexes" / target / pdb
        meta = json.loads((receptor_dir / "metadata.json").read_text())
        if (
            meta["component"] != component
            or meta["pdb"] != pdb
            or meta["target"] != target
            or digest(receptor_dir / "receptor.pdbqt") != meta["receptor_sha256"]
        ):
            raise ValueError("Receptor or pocket mismatch " + pdb)
        try:
            mol = Chem.MolFromSmiles(row["smiles"])
            if len(Chem.GetMolFrags(mol)) != 1:
                raise ValueError("multiple fragments")
            if any(
                s.specified == Chem.StereoSpecified.Unspecified
                for s in Chem.FindPotentialStereo(mol)
            ):
                raise ValueError("unspecified potential stereochemistry")
            ligand(a.data, dict(cid=row["molecule"], smiles=row["smiles"]))
            included = {
                **row,
                "pdb": pdb,
                "inchikey": Chem.MolToInchiKey(mol),
                "charge": Chem.GetFormalCharge(mol),
                "receptor": f"receptors/{pdb}.pdbqt",
                "ligand": f"prepared/{row['molecule']}.pdbqt",
                "center": meta["center"],
                "metal": meta["metal"],
                "source_structure_sha256": meta["pdb_sha256"],
                "water_within_3p5": meta["waters_within_3p5"],
            }
            if included["inchikey"] in {x["inchikey"] for x in accepted[assay]}:
                raise ValueError("duplicate molecular graph")
            accepted[assay].append(included)
        except (ValueError, RuntimeError) as ex:
            exclusions.append(
                dict(
                    target=target, assay=assay, molecule=row["molecule"], reason=str(ex)
                )
            )
    tasks = []
    for assay, group in sorted(accepted.items()):
        target, pdb, _ = rules[assay]
        if len(group) < 4:
            exclusions.extend(
                dict(
                    target=target,
                    assay=assay,
                    molecule=r["molecule"],
                    reason="fewer than four eligible compounds",
                )
                for r in group
            )
            continue
        rec = a.data / group[0]["receptor"]
        rec.parent.mkdir(exist_ok=True)
        shutil.copyfile(
            a.structures / "complexes" / target / pdb / "receptor.pdbqt", rec
        )
        for r in group:
            label_file = f"labels/{r['molecule']}-{assay}.json"
            (a.data / "labels").mkdir(exist_ok=True)
            save(
                a.data / label_file,
                {
                    k: r[k]
                    for k in (
                        "assay",
                        "document",
                        "endpoint",
                        "molecule",
                        "nM",
                        "activity_ids",
                    )
                },
            )
            tasks.append(
                dict(
                    **r,
                    task_id=assay + "-" + r["molecule"],
                    reference=label_file,
                    **{"center_" + axis: v for axis, v in zip("xyz", r["center"])},
                    size_x=24,
                    size_y=24,
                    size_z=24,
                )
            )
    hashes = {
        r[k]: digest(a.data / r[k])
        for r in tasks
        for k in ("reference", "ligand", "receptor")
    }
    bins = json.loads(a.bins.read_text())
    engines = {}
    for engine in ENGINES:
        build = json.loads(
            (
                sources / "reconstruction_controls_round/rebuild" / (engine + ".json")
            ).read_text()
        )
        if digest(Path(bins[engine])) != build["binary_sha256"]:
            raise ValueError(f"Unverified historical binary: {engine}")
        flags = ["--search_counters"] if engine == "stable" else []
        engines[engine] = dict(
            commit=build["revision"],
            tree=build["src_tree"],
            hash=build["binary_sha256"],
            flags=flags,
        )
    lock = dict(
        tasks=tasks,
        seeds=SEEDS,
        engines=engines,
        flags=FLAGS,
        exclusions=exclusions,
        inputs=hashes,
        assay_source_sha256=digest(labels),
        rules_sha256=digest(a.panel / "PROTOCOL.md"),
        planned_runs=len(tasks) * len(ENGINES) * len(SEEDS),
    )
    a.panel.mkdir(parents=True, exist_ok=True)
    file = a.panel / "freeze.json"
    if file.exists() and json.loads(file.read_text()) != json.loads(json.dumps(lock)):
        raise ValueError("Refusing to overwrite a different assay freeze")
    save(file, lock)
    with tarfile.open(a.panel / "inputs.tar.xz", "w:xz") as tar:
        for name in sorted(hashes):
            info = tar.gettarinfo(a.data / name, name)
            info.uid = info.gid = info.mtime = 0
            info.uname = info.gname = ""
            info.mode = 0o644
            with (a.data / name).open("rb") as f:
                tar.addfile(info, f)
    print(
        {k: len(v) for k, v in accepted.items()},
        len(tasks),
        lock["planned_runs"],
        flush=True,
    )


def plan_history(a, root):
    import subprocess

    frozen = a.panel / "freeze.json"
    panel = json.loads(frozen.read_text())
    paths = json.loads(a.bins.read_text())
    base = root / "benchmarks/diverse100"
    specs = json.loads((base / "versions.json").read_text())["sources"]
    engines = {}
    for row in csvrows(base / "engine_lock.csv"):
        name = row["engine"]
        if name in panel["engines"]:
            continue
        flags = row["flags"].split()
        exe = Path(paths[name])
        if digest(exe) != row["elf_sha256"]:
            raise ValueError("ELF mismatch " + name)
        if "--search_counters" in subprocess.check_output(
            [exe, "--help_advanced"], text=True
        ):
            flags.append("--search_counters")
        spec = next(v for v in specs.values() if v["commit"] == row["commit"])
        engines[name] = dict(
            commit=row["commit"],
            tree=spec["src_tree"],
            hash=row["elf_sha256"],
            flags=flags,
        )
    out = a.panel / "history_plan.json"
    obj = dict(
        input_freeze=digest(frozen),
        engines=engines,
        seeds=panel["seeds"],
        planned_additional_runs=len(engines)
        * len(panel["tasks"])
        * len(panel["seeds"]),
        selection="Every remaining configuration of the frozen structural engine registry. All prepared assay compounds, measured Ki/Kd, receptors, seeds, search flags and endpoints inherited from the parent freeze.",
    )
    if out.exists() and json.loads(out.read_text()) != obj:
        raise ValueError("Refusing to replace historical source plan")
    save(out, obj)


def effective_lock(a):
    frozen = a.panel / "freeze.json"
    lock = json.loads(frozen.read_text())
    if a.history:
        history = a.panel / "history_plan.json"
        plan = json.loads(history.read_text())
        if plan["input_freeze"] != digest(frozen) or plan["seeds"] != lock["seeds"]:
            raise ValueError("Assay history plan refers to different inputs")
        lock["engines"] = plan["engines"]
        frozen = history
    return frozen, lock


def run(a, root):
    native = load_module("d100runner", root / "benchmarks/diverse100/run.py")
    frozen, lock = effective_lock(a)
    if digest(a.panel / "PROTOCOL.md") != lock["rules_sha256"]:
        raise ValueError("protocol hash mismatch")
    a.data.mkdir(exist_ok=True, parents=True)
    with tarfile.open(a.panel / "inputs.tar.xz") as t:
        t.extractall(a.data, filter="data")
    if any(digest(a.data / n) != h for n, h in lock["inputs"].items()):
        raise ValueError("input mismatch")
    paths = json.loads(a.bins.read_text())
    for e, b in lock["engines"].items():
        if digest(Path(paths[e])) != b["hash"]:
            raise ValueError("ELF mismatch " + e)
    a.engines = {
        e: dict(path=Path(paths[e]).resolve(), **b) for e, b in lock["engines"].items()
    }
    import platform

    a.protocol_id = lock["rules_sha256"]
    cpu = next(
        (
            v.partition(":")[2].strip()
            for v in Path("/proc/cpuinfo").read_text().splitlines()
            if v.startswith("model name")
        ),
        "unknown",
    )
    a.host = dict(arch=platform.machine(), cpu=cpu, kernel=platform.release())
    a.data = a.data.resolve()
    a.out.mkdir(exist_ok=True, parents=True)
    tasks = [
        (t, e, s, "assay_nominal", lock["flags"], digest(frozen), lock["inputs"], a)
        for t in lock["tasks"]
        for s in lock["seeds"]
        for e in a.engines
    ]
    with ThreadPoolExecutor(max_workers=a.jobs) as pool:
        counts = Counter(
            r["status"] for r in pool.map(lambda j: native.run_one(*j), tasks)
        )
    print(dict(counts), flush=True)


def analyze(a, root):
    from decimal import Decimal

    sys.path.insert(0, str(root / "benchmarks/diverse100"))
    import affinity_archive
    from evaluate_poses import write

    frozen, lock = effective_lock(a)
    tasks = {t["task_id"]: t for t in lock["tasks"]}
    runs = []
    audit = []
    seen = set()
    for path in sorted((a.out / "jobs").glob("*/*/receipt.json")):
        r = json.loads(path.read_text())
        t = tasks[r["task_id"]]
        key = r["task_id"], r["engine"], r["seed"]
        if (
            key in seen
            or r["original_freeze"] != digest(frozen)
            or r["elf_sha256"] != lock["engines"][r["engine"]]["hash"]
        ):
            raise ValueError("Unexpected or duplicate run")
        seen.add(key)
        if digest(a.out / r["log"]) != r["log_sha256"]:
            raise ValueError("log mismatch")
        if r["pose"] and digest(a.out / r["pose"]) != r["pose_sha256"]:
            raise ValueError("pose mismatch")
        audit.append(
            dict(
                task_id=r["task_id"],
                engine=r["engine"],
                seed=r["seed"],
                status=r["status"],
                key=r["key"],
                cpu_s=r["cpu_s"],
                wall_s=r["wall_s"],
                peak_rss_kib=r["peak_rss_kib"],
                hunt_evals=r["hunt_evals"],
                second_evals=r["second_evals"],
                explicit_evals=r["explicit_evals"],
            )
        )
        if r["status"] != "ok":
            continue
        lines = (a.out / r["pose"]).read_text().splitlines()
        if (
            lines[0] != "MODEL 1"
            or lines[-1] != "ENDMDL"
            or not lines[1].startswith("REMARK VINA RESULT:")
        ):
            raise ValueError("Invalid serialized score")
        runs.append(
            dict(
                engine=r["engine"],
                target=t["target"],
                assay=t["assay"],
                endpoint=t["endpoint"],
                receptor=t["pdb"],
                compound=t["molecule"],
                seed=r["seed"],
                value_nM=t["nM"],
                score=Decimal(lines[1].split()[3]),
                cpu_s=r["cpu_s"],
                wall_s=r["wall_s"],
                peak_rss_kib=r["peak_rss_kib"],
                output_sha256=r["pose_sha256"],
            )
        )
    a.results.mkdir(parents=True, exist_ok=True)
    write(a.results / "attempts.csv", audit)
    write(a.results / "scores.csv", runs)
    wanted = {(t, e, s) for t in tasks for e in lock["engines"] for s in lock["seeds"]}
    if seen != wanted or len(runs) != len(wanted):
        raise RuntimeError(
            f"Complete-case ranking pending: {len(runs)}/{len(wanted)} valid, {len(seen)} attempted"
        )
    grades, pairs = affinity_archive.analyze(runs)
    summaries, targets = affinity_archive.report(grades, runs)
    for name, rows in (
        ("strata", grades),
        ("pairs", pairs),
        ("summary", summaries),
        ("targets", targets),
    ):
        write(a.results / (name + ".csv"), rows)
    print(len(runs), len(grades), "complete")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=("freeze", "plan-history", "run", "analyze"))
    p.add_argument("--root", type=Path, default=HERE.parents[3])
    p.add_argument("--panel", type=Path, default=HERE)
    p.add_argument("--history", action="store_true")
    p.add_argument("--labels", type=Path, default=HERE.parent / "labels.csv")
    p.add_argument("--structures", type=Path)
    p.add_argument("--bins", type=Path)
    p.add_argument("--data", type=Path)
    p.add_argument("--out", type=Path)
    p.add_argument("--results", type=Path, default=HERE / "results")
    p.add_argument("--jobs", type=int, default=2)
    p.add_argument("--timeout", type=int, default=240)
    a = p.parse_args()
    {"freeze": freeze, "plan-history": plan_history, "run": run, "analyze": analyze}[
        a.action
    ](a, a.root.resolve())
