"""Independent target held-out SPR Kd test using the preregistered KEAP1 receptor and graphs."""

import argparse
from decimal import Decimal
from itertools import combinations
import json
from math import isclose, sqrt
import os
from pathlib import Path
import resource
import shutil
import statistics
import tarfile
import tempfile
import time

from assay_round import HERE, extra, evaluate, old, run, verify

DIR = HERE / "keap1"
STATE = "4IQK"
SEEDS = (291271, 291277)
ASSAY = "CHEMBL4376062"
RECEPTOR_SHA = "b145cc32fca8d64836b9d6d75db2e53f45d0773381709c59451262b9c5b69027"
CANDIDATE_SHA = "456baf10ee08b43898ac8ba7a68a4560dc6820ac5d5b6e06af0e6d2444a6892c"


def activities():
    source = json.loads((DIR / (ASSAY + ".json")).read_text())
    assert (
        source["page_meta"]["total_count"] == 29 and source["page_meta"]["next"] is None
    )
    return source["activities"]


def prepare(work, receptor):
    from rdkit import Chem
    from rdkit.Chem.Scaffolds import MurckoScaffold
    import sys

    sys.path.insert(0, str(HERE.parent / "kinase_state_affinity/source"))
    from prepare import ligand

    clock, cpu = time.monotonic(), time.process_time()
    dst = work / "prepared"
    dst.mkdir(parents=True, exist_ok=False)
    source = json.loads((receptor / "metadata.json").read_text())
    assert (
        source["pdb"] == STATE
        and run.digest(receptor / "receptor.pdbqt") == RECEPTOR_SHA
    )
    shared = Chem.MolToInchiKey(Chem.MolFromSmiles(source["canonical_smiles"]))
    shutil.copyfile(receptor / "receptor.pdbqt", dst / (STATE + ".pdbqt"))
    (dst / (STATE + ".box")).write_text(
        "".join(
            f"center_{axis} = {v:.5f}\nsize_{axis} = 26\n"
            for axis, v in zip("xyz", source["center"])
        )
    )
    kept, all_rows = [], []
    acids = Chem.MolFromSmarts("[CX3](=[OX1])[OX2H1]")
    for r in sorted(activities(), key=lambda x: x["activity_id"]):
        cid = r["molecule_chembl_id"]
        assert (
            r["assay_chembl_id"] == ASSAY
            and r["document_chembl_id"] == "CHEMBL4373719"
            and r["target_organism"] == "Homo sapiens"
        )
        m = Chem.MolFromSmiles(r["canonical_smiles"])
        reason = ""
        if r["standard_type"] != "Kd":
            reason = "no quantitative Kd"
        elif r["standard_relation"] != "=" or r["standard_units"] != "nM":
            reason = "censored Kd"
        elif len(m.GetSubstructMatches(Chem.MolFromSmarts("N[CH]([*])C(=O)N"))) >= 3:
            reason = "oligopeptide"
        elif any(
            s.specified == Chem.StereoSpecified.Unspecified
            for s in Chem.FindPotentialStereo(m)
        ):
            reason = "unspecified stereochemistry"
        elif Chem.MolToInchiKey(m) == shared:
            reason = "crystallographic 4IQK ligand"
        all_rows.append(
            dict(
                activity_id=r["activity_id"],
                compound=cid,
                endpoint=r["standard_type"],
                relation=r["standard_relation"],
                value=r["standard_value"],
                unit=r["standard_units"],
                exclusion=reason,
            )
        )
        if reason:
            continue
        for _, _, i in m.GetSubstructMatches(acids):
            atom = m.GetAtomWithIdx(i)
            atom.SetFormalCharge(-1)
            atom.SetNumExplicitHs(0)
            atom.SetNoImplicit(True)
        Chem.SanitizeMol(m)
        smi = Chem.MolToSmiles(m)
        ligand(work, dict(cid=cid, smiles=smi))
        kept.append(
            dict(
                target="KEAP1",
                assay=ASSAY,
                endpoint="Kd",
                compound=cid,
                name=cid,
                value_nM=r["standard_value"],
                source_smiles=r["canonical_smiles"],
                smiles=smi,
                formal_charge=Chem.GetFormalCharge(m),
                scaffold=MurckoScaffold.MurckoScaffoldSmiles(mol=m),
                pdbqt_sha256=run.digest(dst / (cid + ".pdbqt")),
            )
        )
    assert len(kept) == 7 and len({r["compound"] for r in kept}) == len(kept)
    evaluate.write(work / "panel.csv", kept)
    evaluate.write(work / "screen.csv", all_rows)
    old.put(
        work / "preparation.json",
        dict(
            cpu_s=time.process_time() - cpu,
            wall_s=time.monotonic() - clock,
            peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            receptor_sha256=RECEPTOR_SHA,
            assay_sha256=run.digest(DIR / (ASSAY + ".json")),
            primary_url="https://doi.org/10.1021/acs.jmedchem.9b00723",
            source_url="https://www.ebi.ac.uk/chembl/api/data/activity.json?assay_chembl_id=CHEMBL4376062&limit=1000",
        ),
    )


def cells(work):
    return [(STATE, r, seed) for seed in SEEDS for r in extra.rows(work / "panel.csv")]


def dock(work, binary, role):
    os.chdir(work)
    sha = run.digest(binary)
    assert sha == (
        CANDIDATE_SHA
        if role == "candidate"
        else json.loads((HERE / "rebuild" / (role + ".json")).read_text())[
            "binary_sha256"
        ]
    )
    (work / "outputs" / role / "nominal").mkdir(parents=True)
    for cell in cells(work):
        run.run_cell(cell, role, binary, "nominal", 12000, sha)


def pack(work):
    with tarfile.open(DIR / "raw.tar.xz", "w:xz") as tar:
        for name in (
            "outputs",
            "prepared",
            "panel.csv",
            "screen.csv",
            "preparation.json",
        ):
            tar.add(work / name, arcname=name)
    for name in ("panel.csv", "screen.csv", "preparation.json"):
        shutil.copyfile(work / name, DIR / name)


def analyze(work, out):
    run.SEEDS = SEEDS
    evaluate.cells = lambda stage: cells(work)
    evaluate.ENGINES = run.ENGINES
    evaluate.STAGES = ("nominal",)
    evaluate.analyze(work, out)
    pairs = old.seed_directions(out, out)
    old.grouped_metrics(out, pairs)
    labels = {
        r["molecule_chembl_id"]: Decimal(r["standard_value"])
        for r in activities()
        if r["standard_type"] == "Kd" and r["standard_relation"] == "="
    }
    native = {}
    input_rows = extra.rows(work / "panel.csv")
    assert (
        set(r["compound"] for r in input_rows) <= labels.keys()
        and run.digest(work / "prepared/4IQK.pdbqt") == RECEPTOR_SHA
    )
    for row in input_rows:
        assert (
            labels[row["compound"]] == Decimal(row["value_nM"])
            and run.digest(work / "prepared" / (row["compound"] + ".pdbqt"))
            == row["pdbqt_sha256"]
        )
    for r in extra.rows(out / "runs.csv"):
        fn = (
            work
            / "outputs"
            / r["engine"]
            / "nominal"
            / f"{STATE}_{r['compound']}_{r['seed']}.pdbqt"
        )
        data = fn.read_bytes()
        assert (
            r["valid"] == "True"
            and run.digest(fn) == r["output_sha256"]
            and data.endswith(b"ENDMDL\n")
        )
        sc = Decimal(data.splitlines()[1].split()[3].decode())
        assert sc == Decimal(r["top_score"])
        native[r["engine"], r["compound"], int(r["seed"])] = sc
    verified = []
    for r in extra.rows(out / "assays.csv"):
        arm = r["engine"]
        ids = sorted(x["compound"] for x in input_rows)
        pred = {m: statistics.median(native[arm, m, s] for s in SEEDS) for m in ids}
        x = [labels[m] for m in ids]
        y = [pred[m] for m in ids]
        rank = lambda v: [sum(u < q for u in v) + (1 + v.count(q)) / 2 for q in v]
        signs = [
            (verify.sign(labels[a] - labels[b]), verify.sign(pred[a] - pred[b]))
            for a, b in combinations(ids, 2)
        ]
        tau = sum(u * v for u, v in signs) / sqrt(
            sum(u != 0 for u, v in signs) * sum(v != 0 for u, v in signs)
        )
        assert isclose(
            statistics.correlation(rank(x), rank(y)), float(r["rho"]), abs_tol=1e-10
        ) and isclose(tau, float(r["tau_b"]), abs_tol=1e-10)
        for a, b in combinations(sorted(ids, key=labels.get), 2):
            if labels[a] == labels[b]:
                continue
            gap = pred[b] - pred[a]
            p = next(
                p
                for p in extra.rows(out / "pairs.csv")
                if p["engine"] == arm and p["stronger"] == a and p["weaker"] == b
            )
            assert (
                gap == Decimal(p["weaker_minus_stronger"])
                and Decimal(p["credit"]) == Decimal(1 + verify.sign(gap)) / 2
            )
            verified.append((a, b, arm))
    historical = {r["scaffold"] for r in extra.rows(run.SOURCE / "panel.csv")}
    current = {r["scaffold"] for r in input_rows}
    old.put(
        out / "verification.json",
        dict(
            source_rows=len(activities()),
            quantitative_kd=sum(r["standard_type"] == "Kd" for r in activities()),
            eligible=len(input_rows),
            native_outputs=len(native),
            verified_pairs=len(verified),
            frozen47_scaffolds=len(historical),
            external_scaffolds=len(current),
            exact_overlap_scaffolds=sorted(current & historical),
        ),
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="action", required=True)
    for mode in ("prepare", "dock", "pack", "check"):
        q = sub.add_parser(mode)
        if mode != "check":
            q.add_argument("work", type=lambda s: Path(s).resolve())
        if mode == "prepare":
            q.add_argument("receptor", type=lambda s: Path(s).resolve())
        if mode == "dock":
            q.add_argument("binary", type=lambda s: Path(s).resolve())
            q.add_argument("role", choices=run.ENGINES)
        if mode == "check":
            q.add_argument("--write", action="store_true")
    a = p.parse_args()
    if a.action == "prepare":
        prepare(a.work, a.receptor)
    if a.action == "dock":
        dock(a.work, a.binary, a.role)
    if a.action == "pack":
        pack(a.work)
    if a.action == "check":
        with tempfile.TemporaryDirectory() as d, tempfile.TemporaryDirectory() as t:
            work = Path(d)
            old.extract(DIR / "raw.tar.xz", work)
            for f in ("screen.csv", "panel.csv", "preparation.json"):
                assert (work / f).read_bytes() == (DIR / f).read_bytes()
            out = DIR if a.write else Path(t)
            analyze(work, out)
            if not a.write:
                for path in out.iterdir():
                    assert path.read_bytes() == (DIR / path.name).read_bytes(), (
                        path.name
                    )


if __name__ == "__main__":
    main()
