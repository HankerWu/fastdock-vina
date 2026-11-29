"""Preserve and restore the original SHA-256 verified GitHub Actions downloads."""
import argparse
import hashlib
import json
import re
import tempfile
import zipfile
from pathlib import Path

PART_BYTES = 200_000


def digest(b):
    return hashlib.sha256(b).hexdigest()


def safe_name(name):
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", name) or name in {".", ".."}:
        raise ValueError(f"Unexpected path component {name!r}")
    return name


def write(path, blob):
    if path.exists() and path.read_bytes() != blob:
        raise ValueError(f"Existing archive content differs at {path}")
    path.write_bytes(blob)


def dump(data):
    return (json.dumps(data, sort_keys=True, indent=2) + "\n").encode()


def pack(args):
    rows = json.loads(args.records.read_text())
    index = args.out / "index.json"
    old = json.loads(index.read_text()) if index.exists() else []
    by_name = {row["name"]: row for row in old}
    for item in rows:
        name = safe_name(item["name"])
        path = Path(item["path"])
        b = path.read_bytes()
        sha = digest(b)
        if sha != item["sha256"] or len(b) != item["bytes"]:
            raise ValueError(f"GitHub artifact size/digest mismatch for {name}")
        with zipfile.ZipFile(path) as archive:
            if archive.testzip() is not None:
                raise ValueError(f"Corrupt GitHub artifact {name}")
        directory = args.out / name
        directory.mkdir(parents=True, exist_ok=True)
        parts = []
        for i, start in enumerate(range(0, len(b), PART_BYTES)):
            chunk = b[start:start+PART_BYTES]
            filename = f"zip.part{i:03d}"
            write(directory / filename, chunk)
            parts.append(dict(file=filename, size=len(chunk), sha256=digest(chunk)))
        info = dict(name=name, id=item["id"], run_id=item["run_id"], producing_sha=item["producing_sha"],
                    archive_sha256=sha, bytes=len(b))
        manifest = dump(dict(info, parts=parts))
        write(directory / "archive.json", manifest)
        row = dict(info, manifest_sha256=digest(manifest))
        if name in by_name and row != by_name[name]:
            raise ValueError(f"Conflicting artifact identity for {name}")
        by_name[name] = row
    args.out.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=args.out, delete=False) as temp:
        temp.write(dump(sorted(by_name.values(), key=lambda r: r["name"])))
    Path(temp.name).replace(index)
    print(f"Verified {len(rows)} archives; index contains {len(by_name)}")


def extract(args):
    for row in json.loads(args.index.read_text()):
        name = safe_name(row["name"])
        folder = args.index.parent / name
        manifest = (folder / "archive.json").read_bytes()
        if digest(manifest) != row["manifest_sha256"]:
            raise ValueError(f"Invalid manifest {name}")
        info = json.loads(manifest)
        if any(row[k] != info[k] for k in info if k != "parts"):
            raise ValueError(f"Index differs from manifest {name}")
        with tempfile.TemporaryFile() as assembly:
            sha = hashlib.sha256()
            for part in info["parts"]:
                b = (folder / safe_name(part["file"])).read_bytes()
                if len(b) != part["size"] or digest(b) != part["sha256"]:
                    raise ValueError(f"Invalid ZIP part in {name}")
                sha.update(b)
                assembly.write(b)
            if assembly.tell() != info["bytes"] or sha.hexdigest() != info["archive_sha256"]:
                raise ValueError(f"Invalid ZIP in {name}")
            assembly.seek(0)
            with zipfile.ZipFile(assembly) as archive:
                names = archive.namelist()
                if len(names) != len(set(names)):
                    raise ValueError(f"Duplicate ZIP entries {name}")
                for entry in archive.infolist():
                    p = Path(entry.filename)
                    if p.is_absolute() or ".." in p.parts:
                        raise ValueError(f"Unexpected ZIP path in {name}")
                    if not entry.is_dir():
                        dest = args.out / name / p
                        dest.parent.mkdir(parents=True, exist_ok=True)
                        write(dest, archive.read(entry))
        print(name, info["archive_sha256"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="op", required=True)
    packer = sub.add_parser("pack")
    packer.add_argument("--records", type=Path, required=True,
                        help="JSON array of downloaded files with name, id, run_id, producing_sha, bytes, sha256 and path")
    unpacker = sub.add_parser("extract")
    unpacker.add_argument("--index", type=Path, required=True)
    for group in (packer, unpacker):
        group.add_argument("--out", type=Path, required=True)
    options = parser.parse_args()
    (pack if options.op == "pack" else extract)(options)
