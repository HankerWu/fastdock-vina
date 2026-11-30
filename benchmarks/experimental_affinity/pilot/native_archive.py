"""Pack native outputs in small immutable volumes or reconstruct them with integrity checks."""
import argparse
import hashlib
import json
import shutil
import tarfile
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
SIZE = 384 * 1024


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def pack(leg, root=HERE):
    source = root / leg
    out = root / "raw"
    out.mkdir(exist_ok=True)
    destination = out / (leg + ".json")
    if destination.exists():
        raise FileExistsError(destination)
    files = {f.relative_to(source).as_posix(): digest(f) for f in sorted(source.rglob("*"))
             if f.is_file() and f.name != "process.json"}
    if "quickrun.log" not in files or not files:
        raise ValueError("missing raw outputs")
    with tempfile.TemporaryDirectory() as d:
        archive_path = Path(d) / "native.tar.xz"
        with tarfile.open(archive_path, "w:xz", preset=3) as archive:
            for name in files:
                info = archive.gettarinfo(str(source / name), arcname=name)
                info.mtime = info.uid = info.gid = 0
                info.uname = info.gname = ""
                with (source / name).open("rb") as data:
                    archive.addfile(info, data)
        parts = {}
        with archive_path.open("rb") as data:
            while chunk := data.read(SIZE):
                name = f"{leg}.tar.xz.{len(parts):04d}"
                with (out / name).open("xb") as f:
                    f.write(chunk)
                parts[name] = hashlib.sha256(chunk).hexdigest()
        metadata = {"parts_in_order": parts, "chunk_bytes": SIZE, "archive_sha256": digest(archive_path),
                    "codec": "tar.xz", "file_sha256": files, "total_archive_bytes": archive_path.stat().st_size}
        destination.write_text(json.dumps(metadata, indent=2) + "\n")


def unpack(leg, destination, root=HERE):
    manifest = json.loads((root / "raw" / (leg + ".json")).read_text())
    destination.mkdir(parents=True)
    with tempfile.TemporaryDirectory() as d:
        archive = Path(d) / "native.tar.xz"
        with archive.open("xb") as f:
            for name, expected in manifest["parts_in_order"].items():
                part = root / "raw" / name
                if part.name != name or digest(part) != expected:
                    raise ValueError("Volume checksum mismatch: " + name)
                with part.open("rb") as src:
                    shutil.copyfileobj(src, f)
        if digest(archive) != manifest["archive_sha256"]:
            raise ValueError("Archive checksum mismatch")
        with tarfile.open(archive, "r:xz") as tar:
            if set(tar.getnames()) != set(manifest["file_sha256"]):
                raise ValueError("Members differ from manifest")
            tar.extractall(destination, filter="data")
    for name, expected in manifest["file_sha256"].items():
        if digest(destination / name) != expected:
            raise ValueError("Raw member checksum mismatch: " + name)
    shutil.copyfile(root / leg / "process.json", destination / "process.json")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("operation", choices=("pack", "unpack"))
    p.add_argument("leg", choices=("complex", "solvent"))
    p.add_argument("destination", nargs="?", type=Path)
    args = p.parse_args()
    if args.operation == "pack":
        pack(args.leg)
    elif args.destination is None:
        p.error("unpack requires a fresh destination directory")
    else:
        unpack(args.leg, args.destination)
