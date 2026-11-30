"""Unpack both archives, recalculate tables and check the source and ELF locks."""
import argparse
import csv
import io
import hashlib
import json
import lzma
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=HERE.parents[2])
    parser.add_argument("--work", type=Path, help="Optional parent directory for temporary extraction")
    parser.add_argument("--master", type=Path, default=HERE.parent / "measurements.csv")
    args = parser.parse_args()
    repo = args.repo.resolve()
    plan = json.loads((HERE / "protocol.json").read_text())
    if sha(HERE / "protocol.json") != "b7b0356c3f8da115b01736b9dba2f7ce68a21a7795e90267433b0e2bb887514b":
        raise ValueError("Protocol hash mismatch")
    for line in (HERE / "SHA256SUMS").read_text().splitlines():
        identity, relative = line.split("  ", 1)
        if sha(HERE / relative) != identity:
            raise ValueError(relative)
    subprocess.run([sys.executable, repo / "benchmarks/cumulative/source/verify.py"], check=True)
    versions = json.loads((repo / "benchmarks/diverse100/versions.json").read_text())["sources"]
    for role in ("official", "parent", "stable"):
        spec = plan["arms"][role]
        if versions[role]["src_tree"] != spec["src_tree"] or versions[role]["commit"] != spec["source"]:
            raise ValueError("Mismatch with authenticated source registry " + role)
    production = subprocess.check_output(["git", "-C", repo, "rev-parse", plan["base"] + ":src"], text=True).strip()
    if production != plan["arms"]["stable"]["src_tree"]:
        raise ValueError("Different starting production source")
    for arm in ("parent", "stable", "halton"):
        identity = plan["arms"][arm]
        tree = subprocess.check_output(["git", "-C", repo, "rev-parse", identity["source"] + ":src"], text=True)
        if tree.strip() != identity["src_tree"]:
            raise ValueError(arm)
    candidate = lzma.decompress((HERE / "candidate.vina.xz").read_bytes())
    if hashlib.sha256(candidate).hexdigest() != plan["arms"]["halton"]["elf"]:
        raise ValueError("Changed research ELF")
    baseline = repo / "benchmarks/diverse100/native_extension/hosted"
    manifest = json.loads((baseline / "engines.json").read_text())
    payload = bytearray()
    for part in manifest["parts"]:
        data = (baseline / part["file"]).read_bytes()
        if hashlib.sha256(data).hexdigest() != part["sha256"]:
            raise ValueError(part["file"])
        payload.extend(data)
    if hashlib.sha256(payload).hexdigest() != manifest["archive_sha256"]:
        raise ValueError("Archived control bundle hash")
    with tarfile.open(fileobj=io.BytesIO(payload)) as archive:
        for role in ("official", "parent", "stable"):
            elf = plan["arms"][role]["elf"]
            if hashlib.sha256(archive.extractfile(elf).read()).hexdigest() != elf:
                raise ValueError("Archived control " + role)
    with tarfile.open(HERE / "build/compiled-controls.tar.xz") as archive:
        with (HERE / "build/source_checks.csv").open() as stream:
            for row in csv.DictReader(stream):
                binary = archive.extractfile(row["source"] + "/vina").read()
                if (hashlib.sha256(binary).hexdigest() != row["rebuild_sha256"] or
                        row["rebuild_pool_sha256"] != row["archive_pool_sha256"]):
                    raise ValueError("Rebuilt control " + row["source"])
    with tempfile.TemporaryDirectory(dir=args.work) as tmp:
        work = Path(tmp)
        old, fresh, out = work / "archive", work / "fresh", work / "recalculated"
        subprocess.run([sys.executable, repo / "benchmarks/research_rebuild/native/archive.py",
                        "unpack", old], check=True)
        with tarfile.open(HERE / "raw.tar.xz") as archive:
            archive.extractall(fresh, filter="data")
        with tarfile.open(HERE / "observers.tar.xz") as archive:
            archive.extractall(fresh, filter="data")
        subprocess.run([sys.executable, HERE / "analyze.py", repo, old, fresh, out, "--master", args.master], check=True)
        expected = sorted(p.name for p in (HERE / "results").iterdir())
        if expected != sorted(p.name for p in out.iterdir()):
            raise ValueError("Result inventory differs")
        for name in expected:
            if (out / name).read_bytes() != (HERE / "results" / name).read_bytes():
                raise ValueError("Result differs: " + name)
    subprocess.run([sys.executable, HERE / "folr2_transfer/readout.py", repo, args.master], check=True)
    print("Verified source/ELF identities, archived job hashes and every published statistical table.")


if __name__ == "__main__":
    main()
