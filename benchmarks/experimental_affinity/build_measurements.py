"""Derive tabular measurements and pair uncertainties solely from source evidence."""
import argparse
import csv
import hashlib
import itertools
import json
import math
import tarfile
from collections import defaultdict
from pathlib import Path

from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold

HERE = Path(__file__).resolve().parent
SOURCES = HERE / "sources"
UNITS = {"nM": 1e-9, "uM": 1e-6}


def rows(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def table(path, records):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, list(records[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(records)


def chemrow(ligand, smiles, database, model="", note=""):
    mol = Chem.MolFromSmiles(smiles)
    return dict(ligand_id=ligand, database=database, source_smiles=smiles,
                canonical_isomeric_smiles=Chem.MolToSmiles(mol),
                inchikey=Chem.MolToInchiKey(mol), source_formal_charge=Chem.GetFormalCharge(mol),
                fragments=len(Chem.GetMolFrags(mol)),
                isotopes="|".join(str(a.GetIsotope()) for a in mol.GetAtoms() if a.GetIsotope()),
                chiral_centers="|".join(f"{i}:{s}" for i,s in Chem.FindMolChiralCenters(mol, includeUnassigned=True)),
                murcko=MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False),
                historical_model_smiles=model, chemistry_audit=note)


def wibowo(bench):
    result, identities = [], {}
    for row in rows(SOURCES / "wibowo_table1.csv"):
        ligand = row.pop("ligand_id")
        prop = json.loads((bench / "research_rebuild/native/folr1" / (ligand + ".json")).read_text())["PropertyTable"]["Properties"][0]
        mol = Chem.RWMol(Chem.MolFromSmiles(prop["SMILES"]))
        assert Chem.MolToInchiKey(mol) == prop["InChIKey"]
        acids = mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3](=[OX1])[OX2H1]"))
        assert len(acids) == 2
        for _, _, index in acids:
            atom = mol.GetAtomWithIdx(index)
            atom.SetFormalCharge(-1)
            atom.SetNumExplicitHs(0)
            atom.SetNoImplicit(True)
        Chem.SanitizeMol(mol)
        identities[ligand] = chemrow(ligand, prop["SMILES"], "PubChem CID " + str(prop["CID"]),
                                      Chem.MolToSmiles(mol), "Parent acid proxy; historical FOLR1 model deprotonated two carboxylates; assay microstate/salt unresolved.")
        for cell, token in row.items():
            target, ph, _ = cell.split("_")
            ph = ph.removeprefix("pH")
            mode = "direct"
            qualifier = "="
            tier = "core_direct"
            n = ">=3"
            if token == "ND":
                qualifier, n, tier = "ND", "", "missing"
            elif target == "FOLR1" and ligand == "folic_acid" and ph == "7.4":
                mode, tier = "competition", "secondary_competition"
            elif target == "FOLR2" and ligand == "folic_acid":
                qualifier, tier = "<=", "qualified_upper_limit"
            elif target == "FOLR2" and ligand == "aminopterin":
                n = "2"
            elif target == "FOLR2" and ligand == "pemetrexed" and ph == "6.5":
                n, tier = "1", "secondary_single"
            val, _, error = token.partition("±")
            assay = f"WIBOWO-{target}-{ph}-{mode}"
            beta_pdb = {"folic_acid":"4KMZ","methotrexate":"4KN0","aminopterin":"4KN1","pemetrexed":"4KN2"}
            result.append(dict(ligand_id=ligand,target=target,assay_id=assay,endpoint="Kd",
                relation=qualifier,raw_cell=token,raw_value=val if qualifier!="ND" else "",unit="nM",
                raw_error=error,error_kind="SD" if error else "",replicates=n,tier=tier,
                locator=f"Table 1 p15184; {target} pH {ph}; {ligand}",database_id="",
                exposure="historical_revealed" if target=="FOLR1" else "shared_publication_development",
                structure_mapping="4LRH cross-study holo receptor" if target=="FOLR1" else beta_pdb[ligand]+" same-paper complex"))
    return result, identities


def bace(bench):
    historical = {r["compound"]:r for r in rows(bench / "geometry_comparison/affinity/panel.csv") if r["assay"]=="CHEMBL2015090"}
    with tarfile.open(bench / "geometry_comparison/affinity/inputs.tar.xz") as tar:
        data = tar.extractfile("raw/CHEMBL2010674_Ki.json").read()
    assert hashlib.sha256(data).hexdigest()=="ab2abb1fcb1e8b88b01f8ec9c5ed7d8b56b6e5e5ce4563f15022ec936caad323"
    activities = {str(r["activity_id"]):r for r in json.loads(data)["activities"]}
    result, identities = [], {}
    for r in rows(SOURCES / "cumming_tables.csv"):
        a = activities[r["activity_id"]]
        ligand = r["ligand_id"]
        assert (a["molecule_chembl_id"],a["assay_chembl_id"],a["type"],a["relation"]) == (ligand,"CHEMBL2015090","Ki",r["relation"])
        assert math.isclose(float(a["standard_value"])*1e-9,float(r["value"])*UNITS[r["unit"]])
        assert a["units"].replace("μ","u").replace("µ","u")==r["unit"]
        assert math.isclose(float(a["value"]),float(r["value"]))
        h = historical.get(ligand, {})
        identities[ligand] = chemrow(ligand,a["canonical_smiles"],ligand,h.get("smiles",""),
                                      "ChEMBL parent graph; unresolved assay salt/microstate; historical model fixes cyclic guanidinium." if h else "Unassigned stereochemistry; mixture not collapsed into assigned isomer.")
        if r["configuration"] in ("R","S"):
            assert identities[ligand]["chiral_centers"].split(":")[-1]==r["configuration"]
        result.append(dict(ligand_id=ligand,target="BACE1",assay_id="CHEMBL2015090",endpoint="Ki",relation=r["relation"],
                 raw_cell=r["relation"]+r["value"],raw_value=r["value"],unit=r["unit"],raw_error="",error_kind="",
                 replicates=">=2",tier="secondary_enzyme_Ki" if r["relation"]=="=" else "secondary_censored",
                 locator=f"Table {r['table']} p{r['page']} compound {r['paper_compound']}; note 23",
                 database_id=f"ChEMBL activity {a['activity_id']} record {a['record_id']}",
                 exposure="historical_revealed" if h else "shared_publication_development",
                 structure_mapping="4DJW;4GID common receptor fixtures" if h else "not prepared"))
    return result, identities


def t4():
    result, identities = [], {}
    for r in rows(SOURCES / "t4_morton_crosswalk.csv"):
        ligand = r["ligand_id"]
        identities[ligand] = chemrow(ligand,r["source_smiles"],"PDB "+r["pdb"],"",
                                     "Neutral achiral hydrocarbon from source name; no tautomer/salt transformation.")
        ka = float(r["zhou_Ka_1000_per_M"])*1000
        assert abs(1e6/ka-float(r["merski_Kd_uM"]))<0.5
        assert abs(-0.00198720426*302.15*math.log(ka)-float(r["mobley_dG_kcal_mol"]))<0.012
        result.append(dict(ligand_id=ligand,target="T4L_L99A",assay_id="MORTON-L99A-29C",endpoint="Kd",relation="=",
                 raw_cell=r["merski_Kd_uM"],raw_value=r["merski_Kd_uM"],unit="uM",raw_error="",error_kind="",replicates="",
                 tier="development_triangulated",locator="Merski Table 1 p5043, Morton experiment; original numeric page unverified",
                 database_id="",exposure="public_development",structure_mapping=r["pdb"]+" alternate construct; 181L model background"))
    return result, identities


def derive(bench, out):
    measurements, ligands = [], {}
    for records, ids in (wibowo(bench),bace(bench),t4()):
        measurements.extend(records)
        ligands.update(ids)
    t4_data = {r["ligand_id"]:r for r in rows(SOURCES / "t4_morton_crosswalk.csv")}
    for r in measurements:
        r["measurement_id"] = r["assay_id"] + "/" + r["ligand_id"]
        r["p_value"], r["p_bound"], r["p_relation"], r["p_error_scale"] = "", "", "", ""
        if r["relation"]=="ND":
            continue
        conc = float(r["raw_value"])
        p = -math.log10(conc*UNITS[r["unit"]])
        if r["relation"]=="=":
            r["p_value"] = f"{p:.8f}"
        else:
            r["p_bound"] = f"{p:.8f}"
        r["p_relation"] = {"=":"=",">":"<","<=":">="}[r["relation"]]
        if r["raw_error"]:
            r["p_error_scale"]=f"{float(r['raw_error'])/(conc*math.log(10)):.8f}"
        if r["target"]=="T4L_L99A":
            t = t4_data[r["ligand_id"]]
            r["p_error_scale"]=f"{float(t['zhou_Ka_pm_1000_per_M'])/(math.log(10)*float(t['zhou_Ka_1000_per_M'])):.8f}"
    pairs = []
    by_assay = defaultdict(list)
    for r in measurements:
        by_assay[r["assay_id"]].append(r)
    for assay, group in sorted(by_assay.items()):
        for a,b in itertools.combinations(sorted(group,key=lambda r:r["ligand_id"]),2):
            dp, scale, ratio, sep = "", "", "", ""
            if a["p_value"] and b["p_value"]:
                dp = float(b["p_value"])-float(a["p_value"])
                ratio = 10**abs(dp)
                sep = str(ratio>=3).lower()
                dp = f"{dp:.8f}"
                if a["p_error_scale"] and b["p_error_scale"]:
                    scale = f"{math.hypot(float(a['p_error_scale']),float(b['p_error_scale'])):.8f}"
            pairs.append(dict(assay_id=assay,A=a["ligand_id"],B=b["ligand_id"],delta_p_B_minus_A=dp,
                       independent_error_scale=scale,fold_ratio=f"{ratio:.6g}" if ratio!="" else "",
                       at_least_threefold=sep,both_core=int(a["tier"]==b["tier"]=="core_direct"),
                       status="exact" if dp!="" else ("missing" if "ND" in (a["relation"],b["relation"]) else "censored")))
    out.mkdir(parents=True,exist_ok=True)
    table(out/"measurements.csv",measurements)
    table(out/"ligands.csv",[ligands[k] for k in sorted(ligands)])
    table(out/"within_assay_pairs.csv",pairs)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bench",type=Path,default=HERE.parent)
    parser.add_argument("--out",type=Path,default=HERE)
    args=parser.parse_args()
    derive(args.bench,args.out)
