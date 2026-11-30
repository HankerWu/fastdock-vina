"""Archive original deposits, preparation, exclusion ledger, receipts, poses and logs."""
import argparse
import hashlib
import json
from pathlib import Path
import tarfile

HERE=Path(__file__).resolve().parent


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def pack(work):
    sources=[p for d in ("cache","inputs","raw") for p in (work/d).rglob("*") if p.is_file()]
    sources.extend([work/"freeze.json",work/"preparation.log"])
    archive=HERE/"raw.tar.xz"
    with tarfile.open(archive,"w:xz") as target:
        for path in sorted(sources):
            info=target.gettarinfo(str(path),str(path.relative_to(work)))
            info.mtime=info.uid=info.gid=0;info.uname=info.gname="";info.mode=0o644
            with path.open("rb") as stream:target.addfile(info,stream)
    (HERE/"inventory.json").write_text(json.dumps(dict(archive_sha256=digest(archive),
        files={str(f.relative_to(work)):digest(f) for f in sorted(sources)}),indent=2)+"\n")


def unpack(work):
    inventory=json.loads((HERE/"inventory.json").read_text());archive=HERE/"raw.tar.xz"
    if digest(archive)!=inventory["archive_sha256"]:raise ValueError("Archive hash mismatch")
    with tarfile.open(archive) as source:source.extractall(work,filter="data")
    for name,h in inventory["files"].items():
        if digest(work/name)!=h:raise ValueError(name)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("action",choices=["pack","unpack"])
    p.add_argument("work",type=Path);a=p.parse_args()
    (pack if a.action=="pack" else unpack)(a.work)
