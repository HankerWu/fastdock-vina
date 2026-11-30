"""Store fresh raw native coordinates, receipts, logs, and novel prepared ligands."""
import argparse
import hashlib
import io
import json
import tarfile
from pathlib import Path

from run import prepare, sha

EXTRA = ("folic_acid", "aminopterin", "methotrexate", "pemetrexed")


def pack(work, archive):
    files = [*sorted((work/"raw").iterdir()),work/"folate_preparation.json",
             *(work/"inputs"/(name+".pdbqt") for name in EXTRA)]
    if sum(f.suffix==".json" for f in (work/"raw").iterdir()) != 1051:
        raise ValueError("Expected 1,051 native job receipts")
    data=io.BytesIO()
    with tarfile.open(fileobj=data,mode="w:xz",preset=4) as t:
        for path in files:
            info=t.gettarinfo(str(path),str(path.relative_to(work)))
            info.uid=info.gid=info.mtime=0;info.uname=info.gname="";info.mode=0o644
            with path.open("rb") as src: t.addfile(info,src)
    raw=data.getvalue()
    archive.mkdir(parents=True,exist_ok=True)
    parts={}
    for i in range(0,len(raw),200000):
        path=archive/f"raw.xz.part{i//200000:03d}"
        path.write_bytes(raw[i:i+200000]);parts[path.name]=sha(path)
    (archive/"index.json").write_text(json.dumps(dict(files=len(files), receipts=1051,parts=parts,
        archive_sha256=hashlib.sha256(raw).hexdigest()),indent=2)+"\n")


def unpack(work, archive):
    prepare(work)
    spec=json.loads((archive/"index.json").read_text())
    data=bytearray()
    for name,identity in spec["parts"].items():
        p=archive/name
        if sha(p)!=identity: raise ValueError(name)
        data.extend(p.read_bytes())
    if hashlib.sha256(data).hexdigest()!=spec["archive_sha256"]: raise ValueError("Archive hash mismatch")
    with tarfile.open(fileobj=io.BytesIO(data)) as t:
        if len(t.getmembers())!=spec["files"]: raise ValueError("Wrong file count")
        t.extractall(work,filter="data")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("operation",choices=["pack","unpack"]);p.add_argument("work",type=Path)
    p.add_argument("archive",type=Path,default=Path(__file__).resolve().parent/"raw",nargs="?")
    a=p.parse_args()
    (pack if a.operation=="pack" else unpack)(a.work,a.archive)
