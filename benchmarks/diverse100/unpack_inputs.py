"""Reassemble the release cache, verifying every chunk, archive byte, and member hash."""
import argparse
import hashlib
import io
import json
import os
from pathlib import Path
import shutil
import tarfile
import tempfile

HERE=Path(__file__).resolve().parent

def sha(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def restore(parts, inventory, output):
    meta=json.loads((parts/'manifest.json').read_text())
    members=json.loads(inventory.read_text())
    output.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryFile() as full:
        for name,h in meta['chunks'].items():
            source=parts/name
            if sha(source)!=h:raise ValueError('invalid archive chunk '+name)
            with source.open('rb') as src:shutil.copyfileobj(src,full)
        full.seek(0)
        if hashlib.file_digest(full,'sha256').hexdigest()!=meta['archive_sha256']:raise ValueError('archive SHA-256 failed')
        full.seek(0)
        seen=set()
        with tarfile.open(fileobj=full,mode='r|xz') as t:
            for f in t:
                n=f.name
                if n not in members or n in seen or not f.isfile() or Path(n).is_absolute() or '..' in Path(n).parts:
                    raise ValueError('unexpected member '+n)
                path=output/n;path.parent.mkdir(parents=True,exist_ok=True)
                with tempfile.NamedTemporaryFile(dir=path.parent,delete=False) as tmp:
                    name=Path(tmp.name)
                    try:
                        with t.extractfile(f) as src:shutil.copyfileobj(src,tmp)
                        tmp.flush()
                        if sha(name)!=members[n]:raise ValueError('member checksum failed '+n)
                        name.replace(path)
                    finally: name.unlink(missing_ok=True)
                seen.add(n)
        if seen!=set(members):raise ValueError('archive is incomplete')
    print('Verified and restored',len(seen),'frozen members.')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    p.add_argument('--parts',type=Path,default=HERE/'input_cache')
    p.add_argument('--inventory',type=Path,default=HERE/'release/inventory.json')
    a=p.parse_args();restore(a.parts,a.inventory,a.out)
