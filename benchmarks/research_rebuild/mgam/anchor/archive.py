"""Seal or restore the complete unsupervised generation, quench and frozen scoring records."""
import argparse
import hashlib
import json
from pathlib import Path
import tarfile

HERE = Path(__file__).resolve().parent


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def pack(work):
    receipts = sorted(work.glob("*/*/*/native.json"))
    if len(receipts) != 16:
        raise ValueError("Expected all 16 case/seed/arm cells")
    if sum(len(json.loads(p.read_text())) for p in receipts) != 128:
        raise ValueError("Incomplete endpoint accounting")
    files = {str(p.relative_to(work)):p for p in sorted(work.rglob("*")) if p.is_file()}
    archive = HERE / "raw.tar.xz"
    with tarfile.open(archive,"w:xz") as dst:
        for name,path in files.items():
            entry = dst.gettarinfo(str(path),name)
            entry.mtime=entry.uid=entry.gid=0
            entry.uname=entry.gname=""
            entry.mode=0o644
            with path.open("rb") as stream:
                dst.addfile(entry,stream)
    (HERE/"inventory.json").write_text(json.dumps(dict(archive_sha256=sha(archive),
        files={n:sha(p) for n,p in files.items()}),indent=2)+'\n')


def unpack(work):
    index=json.loads((HERE/"inventory.json").read_text())
    src=HERE/"raw.tar.xz"
    if sha(src)!=index["archive_sha256"]:
        raise ValueError("Corrupt archive")
    with tarfile.open(src) as tar:
        tar.extractall(work,filter="data")
    for name,h in index["files"].items():
        if sha(work/name)!=h:
            raise ValueError(name)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["pack","unpack"])
    p.add_argument("work",type=Path)
    args=p.parse_args()
    (pack if args.action=="pack" else unpack)(args.work)
