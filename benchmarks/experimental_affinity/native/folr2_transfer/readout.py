"""Recompute FOLR2 known-site transfer from raw stock outputs and frozen measurements."""
import argparse
import itertools
import math
import hashlib
import json
from pathlib import Path
import sys
import tarfile
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from analyze import cost_summary, rows, summarize, verify_job, write


def report(work, out, master, repo):
    plan = json.loads((HERE / "protocol.json").read_text())
    if hashlib.sha256((HERE / "protocol.json").read_bytes()).hexdigest() != "471b0c016ab24b8e0c643155a99750484084ee4de89bf787d9eafc7488e7b8e8":
        raise ValueError("Changed transfer protocol")
    for key, filename in (("cell_snapshot_sha256", "frozen_cells.csv"), ("cohort_manifest_sha256", "cohort_at_freeze.sha256")):
        if hashlib.sha256((HERE / filename).read_bytes()).hexdigest() != plan[key]:
            raise ValueError(filename)
    cells = rows(HERE / "frozen_cells.csv")
    current = {x["measurement_id"]: x for x in rows(master)}
    scaffolds = {r["compound"]: r["scaffold"] for r in rows(repo / "benchmarks/research_rebuild/native/results/folate_scaffolds.csv")}
    for r in cells:
        m = current[r["measurement_id"]]
        for key in ("endpoint", "tier", "relation", "raw_value", "raw_error", "unit", "p_value", "ligand_id", "assay_id"):
            if m[key] != r[key]:
                raise ValueError("Changed frozen experimental cell " + r["measurement_id"])
    all_runs, assay_rows, audit = [], [], []
    expected = {(a, c, s) for a in plan["arms"] for c in plan["compounds"] for s in plan["seeds"]}
    seen = set()
    for file in sorted((work / "raw").glob("*.json")):
        job = json.loads(file.read_text())
        arm, mol, seed = job["arm"], job["task"]["compound"], job["seed"]
        key = (arm, mol, seed)
        if key in seen or key not in expected:
            raise ValueError(key)
        seen.add(key)
        inputs = {"4KMZ-receptor.pdbqt", mol + ".pdbqt"}
        if job["inputs"] != {k: plan["inputs"][k] for k in inputs}:
            raise ValueError("Unmatched inputs")
        box = [str(val) for k in ("center", "size") for axis, x in zip("xyz", plan[k])
               for val in ("--" + k + "_" + axis, x)]
        options = [*plan["budget"], *plan["arms"][arm]["flags"]]
        if arm in ("halton", "stable"):
            options.append("--search_counters")
        if job["argv"] != ["--receptor", "4KMZ-receptor.pdbqt", "--ligand", mol + ".pdbqt",
                            *box, "--seed", str(seed), "--cpu", "1", *options,
                            "--out", "../raw/" + file.with_suffix(".pdbqt").name]:
            raise ValueError("Transfer command changed")
        score = verify_job(job, file, work / "inputs", plan)
        run = dict(cohort="FOLR2_transfer", budget="nominal", target="FOLR2", assay="Wibowo_direct_ITC",
                   receptor="4KMZ", arm=arm, compound=mol, seed=seed, score=score, status=job["status"],
                   exit_code=job["exit_code"], cpu_s=job["cpu_s"], wall_s=job["wall_s"], rss_kib=job["peak_rss_kib"],
                   **job["counters"])
        all_runs.append(run)
        for r in cells:
            if r["ligand_id"] != mol:
                continue
            ph = r["assay_id"].split("-")[2]
            audit.append(dict(measurement_id=r["measurement_id"], pH=ph, tier=r["tier"], raw_cell=r["raw_cell"],
                original_relation=r["relation"], reported_unit=r["unit"], fitted_pK=r["p_value"], arm=arm,
                seed=seed, score=score, used_for_point_metrics=r["tier"] == "core_direct"))
            if r["tier"] == "core_direct":
                assay_rows.append(dict(**run, pH=ph, endpoint=r["endpoint"], nM=float(r["raw_value"]),
                                       sd_nM=float(r["raw_error"]), scaffold=scaffolds[mol]))
    if seen != expected:
        raise ValueError("Missing transfer receipts")
    compounds, pairs, metrics, contrasts = summarize(assay_rows)
    # Re-read the shared four ligands at exactly the same budget and seed on
    # FOLR1 from the sealed stock coordinates, without using fitted calibrators.
    folr1 = {}
    base = json.loads((HERE.parent / "protocol.json").read_text())
    with tarfile.open(HERE.parent / "raw.tar.xz") as archive:
        for arm, mol in itertools.product(plan["arms"], plan["compounds"]):
            name = f"raw/affinity.4LRH_{mol}.{arm}.89513"
            r = json.load(archive.extractfile(name + ".json"))
            data = archive.extractfile(name + ".pdbqt").read()
            if (r["inputs"][mol + ".pdbqt"] != plan["inputs"][mol + ".pdbqt"]
                    or r["binary_sha256"] != base["arms"][arm]["elf"]
                    or hashlib.sha256(data).hexdigest() != r["pose_sha256"]):
                raise ValueError("Mismatched FOLR1 transfer control")
            folr1[arm, mol] = next(float(l.split()[3]) for l in data.decode().splitlines()
                                   if l.startswith("REMARK VINA RESULT:"))
    exchange = []
    for item in pairs:
        arm, ph = item["arm"], item["pH"]
        a, b = item["ligand_a"], item["ligand_b"]
        r1a, r1b = (current[f"WIBOWO-FOLR1-{ph}-direct/{s}"] for s in (a, b))
        if r1a["tier"] != "core_direct" or r1b["tier"] != "core_direct":
            continue
        y1 = math.log10(float(r1a["raw_value"]) / float(r1b["raw_value"]))
        x1 = folr1[arm, a] - folr1[arm, b]
        sy1 = math.hypot(float(r1a["raw_error"]) / float(r1a["raw_value"]),
                         float(r1b["raw_error"]) / float(r1b["raw_value"])) / math.log(10)
        exchange.append(dict(pH=ph, arm=arm, ligand_a=a, ligand_b=b,
            FOLR1_delta_pK_b_minus_a=y1, FOLR2_delta_pK_b_minus_a=item["measured_pK_b_minus_a"],
            experimental_delta_delta_pK=item["measured_pK_b_minus_a"] - y1,
            independent_first_order_sd=math.hypot(item["independent_first_order_sd"], sy1),
            FOLR1_score_a_minus_b=x1, FOLR2_score_a_minus_b=item["score_a_minus_b"],
            empirical_delta_delta_score=item["score_a_minus_b"] - x1))
    out.mkdir(parents=True, exist_ok=True)
    for filename, data in (("processes.csv", all_runs), ("measurement_audit.csv", audit),
                           ("core_compounds.csv", compounds), ("core_pairs.csv", pairs),
                           ("core_metrics.csv", metrics), ("core_contrasts.csv.gz", contrasts),
                           ("costs.csv", cost_summary(all_runs)), ("isoform_exchange.csv", exchange)):
        write(out / filename, data)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo", type=Path)
    p.add_argument("master", type=Path)
    p.add_argument("--work", type=Path)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    if bool(a.work) != bool(a.out):
        p.error("--work and --out are paired")
    if a.work:
        report(a.work, a.out, a.master, a.repo)
        return
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        with tarfile.open(HERE / "raw.tar.xz") as source:
            source.extractall(work, filter="data")
        report(work, work / "tables", a.master, a.repo)
        for path in (HERE / "results").iterdir():
            if path.read_bytes() != (work / "tables" / path.name).read_bytes():
                raise ValueError(path)
    print("Verified 16 FOLR2 transfer jobs, 8 experimental cells and all point/limit exclusions.")


if __name__ == "__main__":
    main()
