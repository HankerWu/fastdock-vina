"""Freeze exact ChEMBL binding labels for a small independent panel. No docking scores enter selection."""
from pathlib import Path
import argparse
import concurrent.futures
import csv
import gzip
import hashlib
import io
import json
import math
import statistics
import time
import urllib.parse
import urllib.request
from collections import defaultdict

HERE = Path(__file__).resolve().parent
API = "https://www.ebi.ac.uk/chembl/api/data/"
TARGETS = {"PPARG":"P37231","ESR2":"Q92731","ADRB2":"P07550","BRD4":"O60885","HSP90AA1":"P07900","CA2":"P00918"}
MAXIMUM = 12


def fetch(cache, key, resource, **query):
    url = API + resource + ".json" + ("?" + urllib.parse.urlencode(query) if query else "")
    file = cache / (key + ".json.gz")
    if not file.exists():
        for attempt in range(3):
            try:
                with urllib.request.urlopen(url, timeout=50) as stream:
                    raw = stream.read()
                json.loads(raw)
                file.write_bytes(gzip.compress(raw,mtime=0))
                break
            except Exception:
                if attempt == 2: raise
                time.sleep(1+attempt)
    raw = gzip.decompress(file.read_bytes())
    return json.loads(raw), {"file":file.name,"url":url,"sha256":hashlib.sha256(raw).hexdigest()}


def collect(cache, target):
    records, inventory, screening = [], [], []
    accession = TARGETS[target]
    obj, item = fetch(cache,target+"_target","target",target_components__accession=accession,limit=100)
    inventory.append(item)
    hit, = [r for r in obj["targets"] if r["target_type"]=="SINGLE PROTEIN" and r["organism"]=="Homo sapiens"
            and [x["accession"] for x in r["target_components"]]==[accession]]
    for endpoint in ("Ki","Kd"):
        groups = defaultdict(lambda: defaultdict(list))
        for offset in (0,200):
            obj,item = fetch(cache, f"{target}_{endpoint}_{offset}", "activity",
                             target_chembl_id=hit["target_chembl_id"],standard_type=endpoint,standard_units="nM",
                             standard_relation="=",pchembl_value__isnull="false",assay_type="B",
                             order_by="activity_id",limit=200,offset=offset)
            inventory.append(item)
            for a in obj["activities"]:
                if a["data_validity_comment"] or a["potential_duplicate"] or a["assay_variant_mutation"] or a["assay_variant_accession"]:
                    continue
                if not a["canonical_smiles"] or "." in a["canonical_smiles"] or float(a["standard_value"])<=0:
                    continue
                groups[a["assay_chembl_id"]][a["molecule_chembl_id"]].append(a)
            if not obj["page_meta"]["next"]: break
        for assay, molecules in sorted(groups.items()):
            if len(molecules)<6: continue
            groups_ok = []
            for mol, replicas in sorted(molecules.items()):
                values = [float(r["standard_value"]) for r in replicas]
                if max(values)/min(values)>3 or len({r["canonical_smiles"] for r in replicas})!=1: continue
                groups_ok.append((mol,replicas,statistics.median(values)))
            if len(groups_ok)<6: continue
            obj,item = fetch(cache,assay,"assay/"+assay)
            inventory.append(item)
            # Confidence 9 is direct assignment to the exact target. Single binding assay and publication.
            if obj["confidence_score"]!=9 or obj["assay_type"]!="B" or obj["assay_organism"]!="Homo sapiens": continue
            if obj.get("variant_sequence"): continue
            desc=obj["description"].lower()
            if any(t in desc for t in ("mutant", "allosteric","covalent","irreversible")): continue
            selected = groups_ok[:MAXIMUM]  # molecule ID ordering, no sorting on affinity.
            vals=[r[2] for r in selected]
            if max(vals)/min(vals)<10: continue
            screening.append(dict(target=target,endpoint=endpoint,assay=assay,n=len(selected),description=obj["description"]))
            for mol,replicas,median in selected:
                records.append(dict(target=target,uniprot=accession,target_id=hit["target_chembl_id"],endpoint=endpoint,
                             assay=assay,document=obj["document_chembl_id"],molecule=mol,smiles=replicas[0]["canonical_smiles"],
                             nM=median,activity_ids=",".join(str(r["activity_id"]) for r in replicas),
                             observations_nM=",".join(r["standard_value"] for r in replicas)))
            break
    return records, inventory, screening


def write_csv(path, rows):
    if not rows: return
    with path.open("w") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n");w.writeheader();w.writerows(rows)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache",type=Path,required=True)
    p.add_argument("--output",type=Path,default=HERE)
    a=p.parse_args()
    a.cache.mkdir(parents=True,exist_ok=True); a.output.mkdir(parents=True,exist_ok=True)
    status,info=fetch(a.cache,"status","status")
    labels=[]; inventory=[info]; assays=[]; failures={}
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
        futures={s:pool.submit(collect,a.cache,s) for s in sorted(TARGETS)}
        for target,f in futures.items():
            try:
                r,i,s=f.result();labels+=r;inventory+=i;assays+=s
            except Exception as err:
                failures[target]=repr(err)
    write_csv(a.output/"labels.csv",labels);write_csv(a.output/"assays.csv",assays)
    (a.output/"sources.json").write_text(json.dumps(dict(version=status["chembl_db_version"],sources=inventory,
        failures=failures,targets=TARGETS),indent=2)+"\n")
    print(f"{len(labels)} labels in {len(assays)} assays",failures)


if __name__=="__main__": main()
