"""Offline independent audit of unit conversions, censoring, published cells and partitions."""
import argparse
import csv
import hashlib
import itertools
import math
import tempfile
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE=Path(__file__).resolve().parent


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def require(test, message):
    if not test:
        raise ValueError(message)


def verify(bench):
    for manifest in ("cohort.sha256", "metadata.sha256"):
        for line in (HERE/manifest).read_text().splitlines():
            digest, path = line.split("  ")
            require(hashlib.sha256((HERE/path).read_bytes()).hexdigest()==digest,path)
    measurements=read(HERE/"measurements.csv")
    by_id={r["measurement_id"]:r for r in measurements}
    require(len(by_id)==len(measurements)==28,"measurement count")
    ligands={r["ligand_id"]:r for r in read(HERE/"ligands.csv")}
    assays={r["assay_id"]:r for r in read(HERE/"sources/assays.csv")}
    constructs={r["construct_id"]:r for r in read(HERE/"sources/constructs.csv")}
    conditions=set()
    for r in measurements:
        a=assays[r["assay_id"]]
        c=constructs[a["construct_id"]]
        identity=ligands[r["ligand_id"]]["inchikey"]
        key=(a["primary_doi"],r["assay_id"],identity,r["endpoint"])
        require(key not in conditions and c["target"]==r["target"],str(key))
        conditions.add(key)
        if r["relation"]=="=":
            factor=9 if r["unit"]=="nM" else 6
            expect=factor-math.log10(float(r["raw_value"]))
            require(abs(float(r["p_value"])-expect)<6e-9,r["measurement_id"])
        else:
            require(not r["p_value"],"censor converted to point")
            if r["relation"]=="ND":
                require(not r["p_bound"],"missing label converted to bound")
    orig=read(bench/"diverse100/holdout_round/assay/folr1_itc.csv")
    for r in orig:
        mode="direct" if r["protocol_group"]=="direct" else "competition"
        rec=by_id["WIBOWO-FOLR1-"+r["pH"]+"-"+mode+"/"+r["ligand"].replace(" ","_")]
        require((float(r["Kd_nM"]),float(r["SD_nM"]))==(float(rec["raw_value"]),float(rec["raw_error"])),str(r))
    missing = by_id["WIBOWO-FOLR2-6.5-direct/aminopterin"]
    require(missing["relation"]=="ND","ND")
    censored=by_id["CHEMBL2015090/CHEMBL2011996"]
    require(censored["p_relation"]=="<" and float(censored["p_bound"])==5,"Ki bound")
    require(len([r for r in measurements if r["tier"]=="core_direct"])==11,"direct core")
    require(len([r for r in measurements if r["tier"]=="secondary_enzyme_Ki"])==6,"BACE historical")
    groups=defaultdict(list)
    for r in measurements:
        groups[r["assay_id"]].append(r)
    pairs=read(HERE/"within_assay_pairs.csv")
    require(len(pairs)==sum(math.comb(len(g),2) for g in groups.values()),"pair completeness")
    for pair in pairs:
        a,b=(by_id[pair["assay_id"]+"/"+pair[k]] for k in ("A","B"))
        if pair["status"]=="exact":
            expected=float(b["p_value"])-float(a["p_value"])
            require(abs(expected-float(pair["delta_p_B_minus_A"]))<1e-7,"pair sign/value")
            # Ratio from raw values, including mixed nM/uM for BACE1.
            conc=[float(r["raw_value"])*(1 if r["unit"]=="nM" else 1000) for r in (a,b)]
            three=max(conc)>=3*min(conc)
            require(three==(pair["at_least_threefold"]=="true"),"ratio")
        else:
            require(not pair["delta_p_B_minus_A"],"pair censoring")
    sep=Counter(p["assay_id"] for p in pairs if p["at_least_threefold"]=="true")
    require((sep["WIBOWO-FOLR1-6.5-direct"],sep["WIBOWO-FOLR1-7.4-direct"],sep["CHEMBL2015090"])==(4,2,14),"historical separation")
    for alias in read(HERE/"sources/aliases.csv"):
        require(alias["measurement_id"] in by_id,"unmatched mirror")
    splits=defaultdict(list)
    for r in read(HERE/"split_membership.csv"):
        require(r["measurement_id"] in by_id,"unmapped split")
        splits[(r["protocol"],r["fold"])].append(r)
    for (scheme,fold),members in splits.items():
        require(len({r["measurement_id"] for r in members})==len(members),"duplicated split member")
        train={ligands[r["ligand_id"]]["inchikey"] for r in members if r["role"]=="train"}
        test={ligands[r["ligand_id"]]["inchikey"] for r in members if r["role"]=="test"}
        require(not train & test,"ligand leak")
        if scheme=="B":
            for n in read(HERE/"chemical_neighbors.csv"):
                if n["linked"]!="1":
                    continue
                keys={ligands[n[k]]["inchikey"] for k in ("A","B")}
                require(not(keys & train and keys & test),"scaffold or fingerprint leak")
        if scheme=="E":
            require(not test,"false external denominator")
    with tempfile.TemporaryDirectory() as t:
        out=Path(t)
        for script,args in [("build_measurements.py",["--bench",str(bench),"--out",t]),
                            ("freeze_splits.py",["--source",t,"--out",t]),
                            ("structure_audit.py",["--out",str(out/"protein_neighbors.csv")])]:
            subprocess.run([sys.executable,str(HERE/script),*args],check=True)
        for result in out.glob("*.csv"):
            require(result.read_bytes()==(HERE/result.name).read_bytes(),result.name+" rebuild differs")
    print(f"Verified {len(by_id)} published cells, {len(ligands)} chemical identities, {len(pairs)} within-assay pairs, {len(splits)} split folds and 4 structure snapshots.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bench",type=Path,default=HERE.parent)
    verify(p.parse_args().bench)
