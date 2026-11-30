"""Add immutable native candidate cohorts and same-assay receptor strata to the ledger."""
import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
CANDIDATE = "b3c5e4696f62319a0bf4e59b252b61298bfda8c3"
SOURCES = {"official":"8eb40404f4f45608acb3b01427587ac049f27c1f",
           "parent":"05ec6ed580999d9c541664673c6dfe46b89be0f5",
           "stable":"1c672a8e2ce12c7a16e20172a3315ea5a19c23d8",
           "halton":CANDIDATE, "iid":CANDIDATE}


def rows(fields):
    out=[]
    def append(r, evidence, **values):
        role=r["engine"]
        row=dict(round_source=CANDIDATE,role="candidate" if role=="halton" else role,
                 engine_source=SOURCES[role],evidence_file="benchmarks/research_rebuild/native/results/"+evidence,**values)
        out.append({k:str(row.get(k,"")) for k in fields})

    for file in ("summary.csv","affinity_assays.csv"):
        with (HERE/"native/results"/file).open() as inp:
            for r in csv.DictReader(inp):
                if file=="summary.csv":
                    append(r,file,task="pose",cohort=r["cohort"], target="FOLR1" if r["cohort"].startswith("folr1") else "ALL",
                           planned=r["attempted"],observed=r["valid"],mean_top1_A=r["target_mean_top1_A"],
                           median_top1_A=r["task_p50_A"],p95_A=r["task_p95_A"],mean_best5_A=r["target_mean_best5_A"],
                           mean_oracle_A=r["target_mean_oracle_A"],mean_regret_A=r["target_mean_regret_A"])
                elif r["level"]=="assay":
                    condition=" ".join(s for s in (r["assay"],r["method"],r["pH"]) if s)
                    append(r,file,task="affinity",cohort="nominal",target=r["target"],assay=condition,receptor=r["receptor"],
                           planned=r["n"],observed=r["n"],rho=r["rho"],tau_b=r["tau_b"],
                           correct_3x=r["correct_3x"],pairs_3x=r["pairs_3x"])
    for r in csv.DictReader((HERE / "mgam/results/summary.csv").open()):
        role = r["arm"]
        evidence = "benchmarks/research_rebuild/mgam/results/summary.csv"
        metrics = dict(mean_top1_A=r["top1_A"], median_top1_A=r["p50_A"], p95_A=r["p95_A"],
                       mean_best5_A=r["best5_A"], mean_oracle_A=r["oracle_A"],
                       mean_regret_A=r["regret_A"], cpu_s=r["cpu_s"], wall_s=r["wall_s"])
        row = dict(round_source=CANDIDATE, role="candidate" if role=="halton" else role,
                   engine_source=SOURCES[role], task="pose", cohort="mgam_nominal_"+r["cohort"],
                   target="MGAM", planned=r["planned"], observed=r["valid"], evidence_file=evidence, **metrics)
        out.append({k: str(row.get(k, "")) for k in fields})
    for folder, cohort in (("cost", "production_halton"), ("cost_four", "four_source")):
        evidence = Path(folder) / "results/verified.json"
        result = json.loads((HERE / evidence).read_text())
        row = dict(round_source=CANDIDATE, role="candidate", engine_source=CANDIDATE,
                   task="cost_eligibility", cohort=cohort, target="FOLR1", receptor="4LRH",
                   planned=result["planned"], observed=result["qualified"],
                   evidence_file=str(Path("benchmarks/research_rebuild") / evidence))
        out.append({k: str(row.get(k, "")) for k in fields})
    # Use the generator commit for these two pipelines; their frozen local optimizer is the stable ELF.
    anchor_evidence = Path("mgam/anchor/results/summary.csv")
    for r in csv.DictReader((HERE / anchor_evidence).open()):
        row = dict(round_source=CANDIDATE, role=r["arm"]+"_rigid",
                   engine_source="b1f517fb883442a786d1f412221e1621c6823931",
                   task="pose", cohort="mgam_rigid_proposal_"+r["cohort"], target="MGAM",
                   planned=r["planned_cells"], observed=r["nonempty"], mean_top1_A=r["mean_top1_A"],
                   median_top1_A=r["p50_top1_A"], p95_A=r["p95_top1_A"], mean_best5_A=r["mean_best5_A"],
                   mean_oracle_A=r["mean_oracle_A"], mean_regret_A=r["mean_regret_A"],
                   evidence_file=str(Path("benchmarks/research_rebuild") / anchor_evidence))
        out.append({k: str(row.get(k, "")) for k in fields})
    default_evidence = Path("mgam/defaults/results/summary.csv")
    for r in csv.DictReader((HERE / default_evidence).open()):
        role = r["engine"]
        row = dict(round_source=CANDIDATE, role="candidate" if role=="halton" else role,
                   engine_source=SOURCES[role], task="pose", cohort="mgam_budget_410017_"+r["regime"],
                   target="MGAM", planned=r["planned"], observed=r["valid"], mean_top1_A=r["top1_A_mean"],
                   median_top1_A=r["top1_P50_A"], p95_A=r["top1_P95_A"], mean_best5_A=r["best5_A_mean"],
                   mean_oracle_A=r["oracle_A_mean"], mean_regret_A=r["regret_A_mean"],
                   cpu_s=r["cpu_s"], wall_s=r["wall_s"],
                   evidence_file=str(Path("benchmarks/research_rebuild") / default_evidence))
        out.append({k: str(row.get(k, "")) for k in fields})
    history = Path("audit/local_fill/report/combined_distributions.csv")
    lock = {r["engine"]:r["commit"] for r in csv.DictReader((HERE.parent / "diverse100/engine_lock.csv").open())}
    groups = {}
    for r in csv.DictReader((HERE / history).open()):
        if r["support"]=="observed" and r["weighting"]=="target":
            groups.setdefault((r["engine"], r["seed"]), {})[r["metric"]] = r
    for (role, seed), metrics in sorted(groups.items()):
        top = metrics["top1_A"]
        row = dict(round_source=CANDIDATE, role=role, engine_source=lock[role], task="pose",
                   cohort="diverse100_historical_native_first_"+seed, target="ALL",
                   planned=top["attempted"], observed=top["valid"], mean_top1_A=top["mean"],
                   median_top1_A=top["median"], p95_A=top["p95"], mean_best5_A=metrics["best5_A"]["mean"],
                   mean_oracle_A=metrics["oracle_A"]["mean"], mean_regret_A=metrics["regret_A"]["mean"],
                   evidence_file=str(Path("benchmarks/research_rebuild") / history))
        out.append({k: str(row.get(k, "")) for k in fields})
    evidence = Path("audit/local_fill/retry/cells.csv")
    with (HERE / evidence).open() as stream:
        retry, = csv.DictReader(stream)
    receipt = json.loads((HERE / evidence.parent / "comparison.json").read_text())["retry"]
    row = dict(round_source=CANDIDATE, role="early", engine_source=lock["early"], task="pose",
               cohort="historical_native_separate_timeout_retry", target=retry["target"], receptor="8G3S",
               planned=1, observed=int(retry["status"]=="ok"), mean_top1_A=retry["top1_A"],
               median_top1_A=retry["top1_A"], p95_A=retry["top1_A"], mean_best5_A=retry["best5_A"],
               mean_oracle_A=retry["oracle_A"], mean_regret_A=retry["regret_A"],
               cpu_s=receipt["cpu_s"], wall_s=receipt["wall_s"],
               evidence_file=str(Path("benchmarks/research_rebuild") / evidence))
    out.append({k: str(row.get(k, "")) for k in fields})
    return out
