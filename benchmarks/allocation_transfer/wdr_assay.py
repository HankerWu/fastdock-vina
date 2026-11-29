"""Prepare WDR5 graphs independently of experimental poses, run shared native entries and recover assay directions."""

import argparse
import csv
import json
import os
import resource
import shutil
import statistics
import sys
import time
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
sys.path.insert(0, str(BENCH / "cumulative/affinity"))
import run as native

GROUP = "WDR5"
STATE = "6E1Y"
SEEDS = (292031, 292037)
ARMS = ("official", "parent", "stable", "candidate", "de", "blind")
# At fixed pH, the chosen protonation state is an input, not a predicted equilibrium.
GRAPHS = {
    "C1": ("HH7", "Clc1ccc(OCCCNC2=[NH+]CCN2)c(Cl)c1"),
    "C1ccd": ("HH7", "Clc1ccc(OCCCNc2[nH]cc[nH+]2)c(Cl)c1"),
    "C2": ("HLM", "C[C@H](NC(=O)c1cccc(CNC2=[NH+]CCN2)c1)c3cccc(Cl)c3"),
    "C3": ("HLS", "COc1cc(CNC(=O)c2ccc(F)c(CNC3=[NH+]CCN3)c2)cc(OC)c1"),
    "C4": ("HLP", "[O-]C(=O)c1oc(Cn2cc[nH+]c2)cc1"),
    "C5": ("HHM", "Clc1cc(Cl)cc(CNC(=O)c2cccc(Cn3cc[nH+]c3)c2)c1"),
    "C6": ("HLJ", "CN1C=CN(Cc2cc(cc(c2)c3ccc(F)nc3C)C(=O)NCc4ccc(Cl)c(Cl)c4)C1=[NH2+]"),
}


def write_csv(path, rows):
    with path.open("w", newline="") as h:
        writer = csv.DictWriter(h, rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def prepare(work, receptor):
    import gemmi
    from rdkit import Chem
    from rdkit.Chem.MolStandardize import rdMolStandardize
    from rdkit.Chem.Scaffolds import MurckoScaffold

    sys.path.insert(0, str(BENCH / "kinase_state_affinity/source"))
    from prepare import ligand

    clock, cpu = time.monotonic(), time.process_time()
    dst = work / "prepared"
    dst.mkdir(parents=True)
    meta = json.loads((receptor / "metadata.json").read_text())
    assert meta["pdb"] == STATE
    shutil.copyfile(receptor / "receptor.pdbqt", dst / f"{STATE}.pdbqt")
    (dst / f"{STATE}.box").write_text(
        "".join(
            f"center_{ax} = {v:.5f}\nsize_{ax} = 26\n"
            for ax, v in zip("xyz", meta["center"])
        )
    )
    rows = []
    for key, (code, smiles) in GRAPHS.items():
        cif = HERE / "assay" / (code + ".cif")
        block = gemmi.cif.read(str(cif)).sole_block()
        source = next(
            gemmi.cif.as_string(s)
            for t, p, s in block.find(
                "_pdbx_chem_comp_descriptor.", ["type", "program", "descriptor"]
            )
            if t == "SMILES_CANONICAL" and p == "CACTVS"
        )
        m = Chem.MolFromSmiles(smiles)
        graph = Chem.MolFromSmiles(source)
        neutral = rdMolStandardize.Uncharger().uncharge(m)
        # InChI accounts for proton tautomerism; crystal stereochemistry is retained.
        neutral_key = Chem.MolToInchiKey(neutral)
        source_key = Chem.MolToInchiKey(graph)
        assert (neutral_key == source_key) == (key != "C1"), (
            key,
            neutral_key,
            source_key,
        )
        ligand(work, {"cid": key, "smiles": smiles})
        rows.append(
            dict(
                compound=key,
                ccd=code,
                ccd_sha256=native.digest(cif),
                ccd_smiles=source,
                smiles=smiles,
                formal_charge=Chem.GetFormalCharge(m),
                input_neutral_inchikey=neutral_key,
                ccd_inchikey=source_key,
                scaffold=MurckoScaffold.MurckoScaffoldSmiles(mol=m),
                sha256=native.digest(dst / (key + ".pdbqt")),
            )
        )
    write_csv(work / "chemistry.csv", rows)
    (work / "prep.json").write_text(
        json.dumps(
            dict(
                cpu_s=time.process_time() - cpu,
                wall_s=time.monotonic() - clock,
                peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                receptor_sha256=native.digest(dst / f"{STATE}.pdbqt"),
            ),
            indent=2,
        )
        + "\n"
    )


def dock(work, arm, binary):
    binary = binary.resolve()
    os.chdir(work)
    dest = Path("outputs") / arm / "nominal"
    dest.mkdir(parents=True)
    for cid in GRAPHS:
        for seed in SEEDS:
            native.run_cell(
                (STATE, dict(target=GROUP, assay="WDR5_WIN", compound=cid), seed),
                arm,
                binary,
                "nominal",
                12000,
                native.digest(binary),
            )


def analyze(work, out):
    from scipy.stats import spearmanr, kendalltau
    import numpy as np

    out.mkdir(exist_ok=True, parents=True)
    with (HERE / "assay/measurements.csv").open() as h:
        data = list(csv.DictReader(h))
    summary, pairs, costs = [], [], []
    for arm in ARMS:
        pred = {}
        for cid in GRAPHS:
            scores = []
            for seed in SEEDS:
                stem = work / "outputs" / arm / "nominal" / f"{STATE}_{cid}_{seed}"
                r = json.loads(stem.with_suffix(".json").read_text())
                pool = stem.with_suffix(".pdbqt")
                assert r["valid"] and native.digest(pool) == r["output_sha256"]
                lines = pool.read_text().splitlines()
                val = float(
                    next(
                        l for l in lines if l.startswith("REMARK VINA RESULT:")
                    ).split()[3]
                )
                assert (
                    val == r["top_score"]
                    and lines[-1] == "ENDMDL"
                    and r["seed"] == seed
                    and r["compound"] == cid
                )
                scores.append(val)
                costs.append(
                    {
                        k: r[k]
                        for k in (
                            "engine",
                            "compound",
                            "seed",
                            "top_score",
                            "modes",
                            "user_s",
                            "sys_s",
                            "wall_s",
                            "maxrss_kib",
                            "hunt_evals",
                            "second_evals",
                            "explicit_evals",
                            "output_sha256",
                        )
                    }
                )
            pred[cid] = statistics.median(scores)
        for view in ("verified", "deposited_C2_S", "CCD_C1_and_C2_S"):
            for assay in sorted({r["assay"] for r in data}):
                rs = [
                    r
                    for r in data
                    if r["assay"] == assay
                    and (view != "verified" or r["compound"] != "C2")
                ]
                exact = [r for r in rs if r["relation"] == "="]
                score = lambda r: pred[
                    "C1ccd"
                    if view == "CCD_C1_and_C2_S" and r["compound"] == "C1"
                    else r["compound"]
                ]
                x = [float(r["value_nM"]) for r in exact]
                y = [score(r) for r in exact]
                credits = [[], []]
                for a, b in combinations(
                    sorted(rs, key=lambda r: float(r["value_nM"])), 2
                ):
                    eligible = (
                        a["relation"] != ">"
                        and b["relation"] != "<"
                        and float(b["value_nM"]) >= 3 * float(a["value_nM"])
                    )
                    gap = score(b) - score(a)
                    isbound = a["relation"] != "=" or b["relation"] != "="
                    if eligible:
                        credits[int(isbound)].append(float(1 + np.sign(gap)) / 2)
                    pairs.append(
                        dict(
                            arm=arm,
                            view=view,
                            assay=assay,
                            first=a["compound"],
                            second=b["compound"],
                            relation1=a["relation"],
                            measurement1_nM=a["value_nM"],
                            relation2=b["relation"],
                            measurement2_nM=b["value_nM"],
                            score1=score(a),
                            score2=score(b),
                            second_minus_first=gap,
                            provable_threefold=int(eligible),
                            bound_involved=int(isbound),
                        )
                    )
                summary.append(
                    dict(
                        arm=arm,
                        view=view,
                        assay=assay,
                        measured=len(rs),
                        exact_n=len(exact),
                        rho=spearmanr(x, y).statistic
                        if len(set(x)) > 1 and len(set(y)) > 1
                        else "",
                        tau_b=kendalltau(x, y).statistic
                        if len(set(x)) > 1 and len(set(y)) > 1
                        else "",
                        exact_correct=sum(credits[0]),
                        exact_pairs=len(credits[0]),
                        bound_correct=sum(credits[1]),
                        bound_pairs=len(credits[1]),
                    )
                )
    write_csv(out / "assays.csv", summary)
    write_csv(out / "pairs.csv", pairs)
    write_csv(out / "runs.csv", costs)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    opts = p.add_subparsers(dest="act", required=True)
    opts.add_parser("prepare").add_argument("receptor", type=Path)
    dockopt = opts.add_parser("dock")
    dockopt.add_argument("arm", choices=ARMS)
    dockopt.add_argument("binary", type=Path)
    opts.add_parser("analyze").add_argument("out", type=Path)
    o = p.parse_args()
    if o.act == "prepare":
        prepare(o.work, o.receptor)
    if o.act == "dock":
        dock(o.work, o.arm, o.binary)
    if o.act == "analyze":
        analyze(o.work, o.out)
