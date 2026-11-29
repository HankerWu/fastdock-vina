"""Publish, replay or reconstruct byte-identical merged table files. Raw stocks live in their own archives."""

import argparse
import hashlib
import json
from pathlib import Path


def sha(b):
    return hashlib.sha256(b).hexdigest()


def report_files(root):
    return {
        p.relative_to(root).as_posix(): p
        for p in root.rglob("*")
        if p.is_file() and p.relative_to(root).parts[0] not in {"stock", "blobs"}
    }


def publish(result, publication):
    publication.mkdir(parents=True, exist_ok=False)
    rows = []
    for name, source in sorted(report_files(result).items()):
        raw = source.read_bytes()
        path = publication / name
        path.parent.mkdir(exist_ok=True, parents=True)
        row = dict(file=name, size=len(raw), sha256=sha(raw))
        if len(raw) > 600000 and source.name in {
            "receipts.jsonl.gz",
            "selected_receipts.jsonl.gz",
            "ranks.csv.gz",
        }:
            row["parts"] = []
            for n, offset in enumerate(range(0, len(raw), 200000)):
                data = raw[offset : offset + 200000]
                part = path.with_name(path.name + f".part{n:03}")
                part.write_bytes(data)
                row["parts"].append(
                    dict(file=part.name, size=len(data), sha256=sha(data))
                )
        else:
            path.write_bytes(raw)
        rows.append(row)
    (publication / "manifest.json").write_text(json.dumps(rows, indent=2) + "\n")


def consume(result, publication, check):
    rows = json.loads((publication / "manifest.json").read_bytes())
    names = [r["file"] for r in rows]
    if len(names) != len(set(names)) or any(
        Path(n).is_absolute() or ".." in Path(n).parts for n in names
    ):
        raise ValueError("Invalid table inventory")
    if check:
        if set(names) != report_files(result).keys():
            raise ValueError("Replayed table inventory changed")
    else:
        result.mkdir(parents=True, exist_ok=False)
    for row in rows:
        path = publication / row["file"]
        if "parts" in row:
            raw = bytearray()
            for part in row["parts"]:
                if Path(part["file"]).name != part["file"]:
                    raise ValueError("Invalid table part")
                b = (path.parent / part["file"]).read_bytes()
                if len(b) != part["size"] or sha(b) != part["sha256"]:
                    raise ValueError("Damaged table part " + part["file"])
                raw.extend(b)
        else:
            raw = path.read_bytes()
        if sha(raw) != row["sha256"] or len(raw) != row["size"]:
            raise ValueError("Damaged publication " + row["file"])
        target = result / row["file"]
        if check:
            if target.read_bytes() != raw:
                raise ValueError("Replayed bytes changed " + row["file"])
        else:
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(raw)
    print("Verified", len(rows), "complete scientific outputs")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("publish", "verify", "restore"))
    parser.add_argument("result", type=Path)
    parser.add_argument("publication", type=Path)
    a = parser.parse_args()
    if a.action == "publish":
        publish(a.result, a.publication)
    consume(a.result, a.publication, a.action != "restore")
