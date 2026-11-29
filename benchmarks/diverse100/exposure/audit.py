"""Resolve target exposure using frozen accession mappings and the exact pre-panel Git snapshot."""
import argparse
import collections
import csv
import gzip
import json
from pathlib import Path
import re
import subprocess

HERE = Path(__file__).resolve().parent
BASE = "2df3bd8bd78c81937a7a45ef9fbb1cfeeb7d47d6"
AMBIGUOUS_SYMBOLS = {"AR","F2","F10","SRC","REN","ATIC","ALB","GCK","ITK","PNP"}


def load_terms(roster):
    terms = {}
    def add(term, kind, target):
        key = term.upper()
        if key not in terms:
            terms[key] = kind,set()
        terms[key][1].add(target)
    accs = {r["uniprot"]:r["target"] for r in roster}
    for a,t in accs.items():
        add(a,"accession",t)
        add(t,"symbol",t)
    with gzip.open(HERE/"pdbe_mappings.tsv.gz","rt") as stream:
        for r in csv.DictReader(stream,delimiter="\t"):
            add(r["pdb"],"pdb",accs[r["uniprot"]])
    aliases = json.loads((HERE/"aliases.json").read_text())
    for target,ls in aliases.items():
        for alias in ls:
            add(alias,"alias",target)
    phrases = "|".join(re.escape(a) for ls in aliases.values() for a in ls)
    pattern = r"(?<![a-zA-Z0-9])(?:"+phrases+r"|[1-9][a-zA-Z0-9]{3}|[a-zA-Z][a-zA-Z0-9]{1,9})(?![a-zA-Z0-9])"
    return terms, re.compile(pattern,re.I|re.ASCII)


def find_hits(content,terms,pattern):
    found = {}
    for line in content.splitlines():
        for match in pattern.finditer(line):
            term = match.group().upper()
            if term not in terms:
                continue
            kind,targets = terms[term]
            # Avoid numeric scientific notation and common case-sensitive software or ligand tokens.
            if kind=="pdb" and re.fullmatch(r"[0-9]E[0-9]{2}",term):
                continue
            if kind=="symbol" and term in AMBIGUOUS_SYMBOLS and match.group()!=term:
                continue
            for target in targets:
                key = target,kind,term
                if key not in found:
                    snippet = line[max(0,match.start()-45):match.end()+60]
                    found[key] = " ".join(snippet.split())
    return found


def scan(repo,roster):
    git = ["git","-C",str(repo)]
    terms, pattern = load_terms(roster)
    output = subprocess.check_output(git+["ls-tree","-r",BASE,"benchmarks","docs"]).decode()
    files = collections.defaultdict(list)
    for line in output.splitlines():
        header,path = line.split("\t",1)
        files[header.split()[2]].append(path)
    evidence = collections.defaultdict(set)
    with subprocess.Popen(git+["cat-file","--batch"],stdin=subprocess.PIPE,stdout=subprocess.PIPE) as proc:
        for blob,paths in files.items():
            for path in paths:
                for key,sample in find_hits(path,terms,pattern).items():
                    evidence[key].add((path,sample))
            proc.stdin.write((blob+"\n").encode())
            proc.stdin.flush()
            size = int(proc.stdout.readline().split()[2])
            data = proc.stdout.read(size)
            proc.stdout.read(1)
            if b"\0" in data:
                continue
            try:
                content=data.decode("utf-8")
            except UnicodeDecodeError:
                continue
            for key,sample in find_hits(content,terms,pattern).items():
                for path in paths:
                    evidence[key].add((path,sample))
        proc.stdin.close()
    return evidence


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repo",type=Path,default=HERE.parents[2])
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--roster",type=Path,default=HERE.parent/"target_roster.tsv")
    args=p.parse_args()
    roster=list(csv.DictReader(args.roster.open(),delimiter="\t"))
    evidence=scan(args.repo,roster)
    args.out.mkdir(exist_ok=True,parents=True)
    decisions=json.loads((HERE/"decisions.json").read_text())
    classified={}
    with (args.out/"evidence.tsv").open("w") as stream:
        writer=csv.writer(stream,delimiter="\t",lineterminator="\n")
        writer.writerow(["target","kind","token","files","document","snippet"])
        for (target,kind,term),records in sorted(evidence.items()):
            ordered=sorted(records,key=lambda v:(not v[0].endswith("README.md"),not v[0].endswith(".csv"),len(v[0]),v))
            for doc,sample in ordered[:3]:
                writer.writerow([target,kind,term,len({f for f,s in records}),doc,sample])
    for row in roster:
        target=row["target"]
        matches=[(key,values) for key,values in evidence.items() if key[0]==target]
        pdb=sorted(k[2] for k,v in matches if k[1]=="pdb")
        if target in decisions:
            status,reason,doc=decisions[target]
        elif pdb:
            status="human_historical_exposure"
            reason="PDBe maps human accession to a named historical experimental structure. See contextual evidence."
            options={f for k,v in matches if k[1]=="pdb" for f,s in v}
            doc=min(options,key=lambda f:(not f.endswith(("cells.csv","poses.csv","ranks.csv","modes.csv")),not f.endswith("README.md"),len(f),f))
        elif matches:
            status="unresolved_mention"
            reason="Symbol/alias hit without a confirmed human PDB assignment."
            doc=min(f for k,v in matches for f,s in v)
        else:
            status="no_positive_evidence"
            reason="No exact accession, mapped PDB, symbol, or curated alias in covered material."
            doc=""
        classified[target]=dict(status=status,reason=reason,evidence=doc,pdb=pdb)
    (args.out/"classified.json").write_text(json.dumps(classified,sort_keys=True,indent=1)+"\n")
    print(dict(collections.Counter(v["status"] for v in classified.values())))


if __name__=="__main__":
    main()
