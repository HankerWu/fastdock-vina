"""Index the pinned historical benchmark material without counting it as new data."""
import csv
import hashlib
import io
import re
import subprocess
from collections import defaultdict
from pathlib import Path

BASE = "907acd1f3cbbda6ff311639ecbcb2db035b23167"
ROOT = Path(__file__).resolve().parents[3]
PATH_TOPIC = re.compile("affinit|fkbp|kinase|galectin|bace1|folr|mgam|rbp4|retinol|rebuild|cumulative|proton_linkage|_ki(/|$)",re.I)
TEXT_TOPIC = re.compile(rb"\b(?:pK[di]|K[dDiI]|binding affinity|ITC|FEP|RBFE)\b|\xe4\xba\xb2\xe5\x92\x8c\xe5\x8a\x9b")


def inventory():
    listing = subprocess.check_output(["git","-C",ROOT,"ls-tree","-r","--long","-z",BASE,"benchmarks","docs"])
    files = []
    directories = set()
    for record in listing.strip(b"\0").split(b"\0"):
        meta,name = record.split(b"\t",1)
        _,kind,oid,size = meta.split()
        if kind != b"blob":
            continue
        name = name.decode()
        relative = Path(name)
        files.append((name,oid.decode(),int(size)))
        if PATH_TOPIC.search(name):
            directories.add(str(relative.parent))
        elif relative.suffix == ".md" and TEXT_TOPIC.search(subprocess.check_output(
                ["git","-C",ROOT,"cat-file","blob",oid.decode()])):
            directories.add(str(relative.parent))
    groups = defaultdict(list)
    for path,oid,size in files:
        if PATH_TOPIC.search(path) or any(str(p) in directories for p in Path(path).parents):
            groups["/".join(path.split("/")[:2])].append((path,oid,size))
    buf=io.StringIO(newline="")
    writer=csv.writer(buf,lineterminator="\n")
    writer.writerow(["pinned_directory","files","logical_bytes","markdown","scripts","named_failure_files","path_blob_size_sha256"])
    for key,entries in sorted(groups.items()):
        h=hashlib.sha256()
        for path,oid,size in entries:
            h.update(f"{path}\t{oid}\t{size}\n".encode())
        paths=[p for p,_,_ in entries]
        writer.writerow([key,len(entries),sum(r[2] for r in entries),sum(p.endswith(".md") for p in paths),
                         sum(p.endswith((".py",".sh")) for p in paths),
                         sum(bool(re.search("fail|timeout|exclu|reject",Path(p).name,re.I)) for p in paths),h.hexdigest()])
    return buf.getvalue()


if __name__=="__main__":
    print(inventory(),end="")
