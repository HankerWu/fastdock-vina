"""Lossless, content-indexed native mechanism artifacts with SHA-256 verification."""

import argparse
import hashlib
import io
import json
import lzma
from pathlib import Path
import tarfile


def digest(b):
    return hashlib.sha256(b).hexdigest()


def pack(work, archive):
    archive.mkdir(exist_ok=False, parents=True)
    files, unique = {}, {}
    for p in sorted(work.rglob("*")):
        if p.is_file():
            b = p.read_bytes()
            h = digest(b)
            files[p.relative_to(work).as_posix()] = h
            unique.setdefault(h, p)
    stream = io.BytesIO()
    with (
        lzma.open(stream, "wb", preset=4) as compressed,
        tarfile.open(fileobj=compressed, mode="w|") as tar,
    ):
        for h, p in unique.items():
            info = tarfile.TarInfo(h)
            info.size = p.stat().st_size
            with p.open("rb") as f:
                tar.addfile(info, f)
    data = stream.getvalue()
    shards = {}
    for i, offset in enumerate(range(0, len(data), 190000)):
        block = data[offset : offset + 190000]
        name = f"trace-{i:03}.xz.part"
        (archive / name).write_bytes(block)
        shards[name] = digest(block)
    (archive / "manifest.json").write_text(
        json.dumps(
            dict(files=files, shards=shards, stream_sha256=digest(data)),
            indent=2,
            sort_keys=True,
        )
        + "\n"
    )


def restore(work, archive):
    manifest = json.loads((archive / "manifest.json").read_text())
    data = bytearray()
    for name, h in sorted(manifest["shards"].items()):
        b = (archive / name).read_bytes()
        if digest(b) != h:
            raise ValueError(name)
        data.extend(b)
    if digest(data) != manifest["stream_sha256"]:
        raise ValueError("Archive stream changed")
    by_hash = {}
    for name, h in manifest["files"].items():
        p = Path(name)
        if p.is_absolute() or ".." in p.parts:
            raise ValueError(name)
        by_hash.setdefault(h, []).append(work / p)
    work.mkdir(exist_ok=False, parents=True)
    with tarfile.open(fileobj=io.BytesIO(data), mode="r|xz") as tar:
        for member in tar:
            if not member.isfile() or member.name not in by_hash:
                raise ValueError(member.name)
            b = tar.extractfile(member).read()
            if digest(b) != member.name:
                raise ValueError(member.name)
            for p in by_hash.pop(member.name):
                p.parent.mkdir(exist_ok=True, parents=True)
                p.write_bytes(b)
    if by_hash:
        raise ValueError("Missing archive members")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=("pack", "restore"))
    p.add_argument("work", type=Path)
    p.add_argument("archive", type=Path)
    a = p.parse_args()
    (pack if a.action == "pack" else restore)(a.work, a.archive)
