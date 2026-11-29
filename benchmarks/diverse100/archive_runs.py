"""Compact exact native artifacts once per SHA-256; restore and validate reusable job caches."""

import argparse
import io
import json
import shutil
import tarfile
import tempfile
from pathlib import Path

from run import digest, encode, sha, verify_cache


def add(archive, name, data):
    member = tarfile.TarInfo(name)
    member.size = len(data)
    archive.addfile(member, io.BytesIO(data))


def pack(root, archive, regime=None, shard_size=480000):
    archive.mkdir(parents=True, exist_ok=True)
    records = [
        json.loads(f.read_text()) for f in sorted(root.glob("jobs/*/*/receipt.json"))
    ]
    if regime:
        records = [r for r in records if r["regime"] == regime]
    records.sort(key=lambda r: (r["task_id"], r["seed"], r["engine"]))
    if not records or len({r["key"] for r in records}) != len(records):
        raise ValueError("No records or duplicated receipts")
    if not all(verify_cache(root, r) for r in records):
        raise ValueError("Modified native coordinates/log")
    paths = {
        r[k + "_sha256"]: root / r[k] for r in records for k in ("pose", "log") if r[k]
    }
    # Sort by task/engine so neighboring inputs contribute to the compression dictionary.
    with tempfile.TemporaryDirectory(dir=archive) as tmp:
        stream = Path(tmp) / "runs.tar.xz"
        with tarfile.open(stream, "w:xz", preset=6) as tf:
            add(tf, "receipts.jsonl", b"".join(encode(r) + b"\n" for r in records))
            for path in sorted(root.glob("plan-*.json")):
                if regime is None or all(
                    r[3] == regime for r in json.loads(path.read_text())
                ):
                    add(tf, path.name, path.read_bytes())
            for h, path in paths.items():
                add(tf, h, path.read_bytes())
        shards = []
        with stream.open("rb") as f:
            while buf := f.read(shard_size):
                h = digest(buf)
                name = f"raw-{len(shards):03}-{h[:12]}.xz.part"
                (archive / name).write_bytes(buf)
                shards.append({"file": name, "sha256": h, "size": len(buf)})
        index = {
            "compression": "xz",
            "archive_sha256": sha(stream),
            "records": len(records),
            "distinct_payloads": len(paths),
            "shards": shards,
        }
        (archive / "archive.json").write_text(json.dumps(index, indent=2) + "\n")


def restore(root, archive):
    root.mkdir(parents=True, exist_ok=True)
    index = json.loads((archive / "archive.json").read_text())
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        tmp = Path(tmp)
        stream = tmp / "runs.tar.xz"
        with stream.open("wb") as f:
            for item in index["shards"]:
                chunk = (archive / item["file"]).read_bytes()
                if len(chunk) != item["size"] or digest(chunk) != item["sha256"]:
                    raise ValueError(f"Damaged shard {item['file']}")
                f.write(chunk)
        if sha(stream) != index["archive_sha256"]:
            raise ValueError("Archive checksum")
        with tarfile.open(stream, "r:xz") as tf:
            tf.extractall(tmp, filter="data")
        lines = (tmp / "receipts.jsonl").read_bytes().splitlines()
        if len(lines) != index["records"]:
            raise ValueError("Wrong record count")
        for line in lines:
            r = json.loads(line)
            key = r["key"]
            if len(key) != 64 or any(c not in "0123456789abcdef" for c in key):
                raise ValueError("Invalid key")
            dest = root / "jobs" / key[:2] / key
            dest.mkdir(parents=True, exist_ok=True)
            for k, name in (("pose", "pose.pdbqt"), ("log", "native.log")):
                if not r[k]:
                    continue
                if root / r[k] != dest / name:
                    raise ValueError("Receipt artifact location mismatch")
                blob = tmp / r[k + "_sha256"]
                if sha(blob) != r[k + "_sha256"]:
                    raise ValueError("Blob digest mismatch")
                path = dest / name
                if path.exists() and sha(path) != r[k + "_sha256"]:
                    raise ValueError(f"Different existing artifact {path}")
                if not path.exists():
                    try:
                        path.hardlink_to(blob)
                    except OSError:
                        shutil.copyfile(blob, path)
            receipt = dest / "receipt.json"
            if receipt.exists() and json.loads(receipt.read_text()) != r:
                raise ValueError("Conflicting attempt")
            receipt.write_bytes(line + b"\n")
        for plan in tmp.glob("plan-*.json"):
            target = root / plan.name
            if target.exists() and sha(target) != sha(plan):
                raise ValueError("Conflicting frozen schedule")
            shutil.copyfile(plan, target)
    print(f"Verified {len(lines)} receipts, coordinates and logs")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["pack", "restore"])
    p.add_argument("root", type=Path)
    p.add_argument("archive", type=Path)
    p.add_argument("--regime", choices=["nominal", "native", "transfer"])
    a = p.parse_args()
    if a.action == "pack":
        pack(a.root, a.archive, a.regime)
    else:
        restore(a.root, a.archive)
