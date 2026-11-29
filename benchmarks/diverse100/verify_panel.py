"""Verify distributed structural inputs, native outputs and one deterministic native replay per source."""

import argparse
import json
import subprocess
import tempfile
from collections import Counter
from pathlib import Path

from run import digest, encode, rows, sha, verify_cache


def verify(root, data, bins, lock, manifest):
    cases = rows(manifest)
    by_id = {r["task_id"]: r for r in cases}
    spec = json.loads(lock.read_text())
    if (
        len(by_id) != len(cases)
        or spec["tasks"] != len(cases)
        or spec["targets"] != len({r["uniprot"] for r in cases})
        or spec["manifest_sha256"] != sha(manifest)
    ):
        raise ValueError("Invalid case manifest")
    for rel, expected in spec["inputs"].items():
        if sha(data / rel) != expected:
            raise ValueError(f"Input digest changed: {rel}")
    recs = [json.loads(f.read_text()) for f in root.glob("jobs/*/*/receipt.json")]
    if not recs:
        raise ValueError("No native receipts restored")
    plan = set()
    for f in root.glob("plan-*.json"):
        plan.update((r[0], r[1], r[2], r[3]) for r in json.loads(f.read_text()))
    seen = set()
    chosen = {}
    success = Counter()
    missing = Counter()
    valid = []
    here = Path(__file__).resolve().parent
    engines = {r["engine"]: r for r in rows(here / "engine_lock.csv")}
    signed = (
        "task_id",
        "engine",
        "seed",
        "regime",
        "elf_sha256",
        "source_commit",
        "receptor_sha256",
        "ligand_sha256",
        "reference_sha256",
        "protocol_sha256",
        "options",
        "timeout_s",
    )
    protocol = digest(encode([sha(here / "METRICS.md"), sha(here / "PROTOCOL.md")]))
    for r in recs:
        ident = engines[r["engine"]]
        if (
            r["elf_sha256"] != ident["elf_sha256"]
            or r["source_commit"] != ident["commit"]
            or r["protocol_sha256"] != protocol
            or digest(encode({k: r[k] for k in signed})) != r["key"]
        ):
            raise ValueError(
                f"Invalid source, options or protocol identity: {r['key']}"
            )
        t = by_id.get(r["task_id"])
        if not t or any(
            r[k + "_sha256"] != spec["inputs"][t[k]]
            for k in ("receptor", "ligand", "reference")
        ):
            raise ValueError(f"Receipt inputs differ: {r['key']}")
        key = (r["task_id"], r["engine"], r["seed"], r["regime"])
        if key in seen or key not in plan or not verify_cache(root, r):
            raise ValueError(f"Invalid or duplicate native attempt: {key}")
        seen.add(key)
        if r["status"] == "ok":
            pose = (root / r["pose"]).read_bytes()
            if pose.count(b"ENDMDL") != r["published_n"] or not pose:
                raise ValueError("Pool length mismatch")
            valid.append(r)
        success[(r["regime"], r["status"])] += 1
    for t, e, s, g in plan - seen:
        missing[g] += 1
    if bins:
        engines = json.loads(bins.read_text())
        for r in sorted(
            valid, key=lambda r: (r["regime"] != "nominal", r["task_id"], r["seed"])
        ):
            chosen.setdefault(r["engine"], r)
        with tempfile.TemporaryDirectory() as tmp:
            for e, r in chosen.items():
                exe = Path(engines[e]).resolve()
                t = by_id[r["task_id"]]
                out = Path(tmp) / (e + ".pdbqt")
                if sha(exe) != r["elf_sha256"]:
                    raise ValueError(f"ELF mismatch {e}")
                cmd = [
                    str(exe),
                    "--receptor",
                    str((data / t["receptor"]).resolve()),
                    "--ligand",
                    str((data / t["ligand"]).resolve()),
                    "--out",
                    str(out),
                    *r["options"],
                ]
                subprocess.run(
                    cmd,
                    stdout=subprocess.DEVNULL,
                    stderr=subprocess.STDOUT,
                    check=True,
                    timeout=r["timeout_s"],
                )
                if sha(out) != r["pose_sha256"]:
                    raise ValueError(f"Native replay pool changed on {e}")
    return {
        "targets": spec["targets"],
        "tasks": len(cases),
        "planned": len(plan),
        "executed": len(seen),
        "pending_by_regime": dict(missing),
        "status": {"/".join(k): v for k, v in sorted(success.items())},
        "replayed_profiles": sorted(chosen),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("data", type=Path)
    p.add_argument("--bins", type=Path)
    here = Path(__file__).resolve().parent
    p.add_argument("--lock", type=Path, default=here / "panel/lock.json")
    p.add_argument("--manifest", type=Path, default=here / "panel/tasks.csv")
    a = p.parse_args()
    print(json.dumps(verify(a.root, a.data, a.bins, a.lock, a.manifest), indent=2))
