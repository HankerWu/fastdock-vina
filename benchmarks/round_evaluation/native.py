"""Rebuild identities and replay the native-default 3ANR -> 7AKL cell with five binaries."""

import argparse
import hashlib
import json
import subprocess
import sys
import tarfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
sys.path.insert(0, str(BENCH / "geometry_comparison/upstream/four_versions"))
import run_panel
from evaluate import read, verify

ROLES = ("official", "parent", "stable", "differential", "candidate")


def check_source():
    from ledger_rows import CANDIDATE

    src_path = BENCH / "cumulative/source/vina-1.2.7-src.tar.xz"
    official = "8eb40404f4f45608acb3b01427587ac049f27c1f"
    tree = subprocess.check_output(
        ["git", "ls-tree", "-r", official + ":src"], text=True
    )
    expected = {line.split("\t", 1)[1]: line.split()[2] for line in tree.splitlines()}
    source_blobs = {}
    with tarfile.open(src_path) as tar:
        for entry in tar:
            if entry.isfile() and entry.name.startswith("src/"):
                data = tar.extractfile(entry).read()
                source_blobs[entry.name[4:]] = hashlib.sha1(
                    f"blob {len(data)}\0".encode() + data
                ).hexdigest()
    assert expected == source_blobs
    candidate_tree = subprocess.check_output(
        ["git", "rev-parse", CANDIDATE + ":src"], text=True
    ).strip()
    build = json.loads(
        (BENCH / "exploration_allocation/allocation-build.json").read_text()
    )
    assert build["src_tree"] == candidate_tree
    return {
        "official_commit": official,
        "verified_official_blobs": len(expected),
        "candidate_research_commit": build["revision"],
        "candidate_remote_commit": CANDIDATE,
        "candidate_src_tree": candidate_tree,
        "candidate_sha256": build["binary_sha256"],
    }


def replay(work, binaries):
    identities = json.loads(
        (BENCH / "landscape_reconstruction/comparison/builds.json").read_text()
    )["versions"]
    identities["differential"] = identities.pop("candidate")
    identities["candidate"] = json.loads(
        (BENCH / "exploration_allocation/allocation-build.json").read_text()
    )
    work.mkdir(parents=True, exist_ok=False)
    raw = work / "raw"
    raw.mkdir()
    out = HERE / "native"
    out.mkdir(exist_ok=False)
    (default,) = [
        s
        for s in run_panel.panel(work / "fixtures")
        if s[0] == "default" and s[2]["pdb"] == "3ANR"
    ]
    rows, ranks, receipts = [], [], {}
    run_panel.PRO_COUNTERS += ("differential",)
    for role, binary in zip(ROLES, binaries, strict=True):
        record = identities[role]
        assert (
            run_panel.digest(binary) == record["binary_sha256"]
            and binary.read_bytes()[:4] == b"\x7fELF"
        )
        revision = record["revision"]
        tree = subprocess.check_output(
            ["git", "rev-parse", revision + ":src"], text=True
        ).strip()
        assert tree == record["src_tree"]
        receipts[role] = {
            "revision": revision,
            "src_tree": tree,
            "binary_sha256": run_panel.digest(binary),
        }
        for arg in ("--version", "--help", "--help_advanced"):
            result = subprocess.check_output([str(binary), arg])
            receipts[role][arg] = (
                result.decode().strip()
                if arg == "--version"
                else hashlib.sha256(result).hexdigest()
            )
        execute = run_panel.execute

        def record_argv(cmd, log, timeout, execute=execute):
            log.with_suffix(".argv.json").write_text(json.dumps(cmd, indent=2) + "\n")
            return execute(cmd, log, timeout)

        run_panel.execute = record_argv
        try:
            row, modes = run_panel.dock((role, binary, raw, default))
        finally:
            run_panel.execute = execute
        assert row["status"] == "ok"
        rows.append(row)
        ranks.extend(modes)
    run_panel.csvfile(out / "cells.csv", rows)
    run_panel.csvfile(out / "ranks.csv", ranks)
    with tarfile.open(out / "raw.tar.xz", "w:xz") as tar:
        for f in sorted(raw.iterdir()):
            tar.add(f, arcname=f.name)
    (out / "identity.json").write_text(json.dumps(receipts, indent=2) + "\n")


def check_clean_candidate():
    from ledger_rows import CANDIDATE

    clean = HERE / "clean_eight"
    first = BENCH / "exploration_allocation/allocation/eight"
    build = json.loads((HERE / "builds/remote_candidate.json").read_text())
    source = json.loads((HERE / "native/source.json").read_text())
    assert build["revision"] == source["candidate_remote_commit"] == CANDIDATE
    assert build["src_tree"] == source["candidate_src_tree"]
    assert build["binary_sha256"] == source["candidate_sha256"]
    for file in ("binary.sha256", "ranks.csv", "verification.json"):
        assert (clean / file).read_bytes() == (first / file).read_bytes(), file
    assert (clean / "binary.sha256").read_text().strip() == build["binary_sha256"]
    assert verify(clean, 80) == json.loads((clean / "verification.json").read_text())
    fields = (
        "pool_sha256",
        "hunt_evals",
        "second_evals",
        "explicit_evals",
        "modes",
        "status",
    )

    def signatures(folder):
        return {
            r["key"]: tuple(r[k] for k in fields) for r in read(folder / "cells.csv")
        }

    assert signatures(clean) == signatures(first)
    print(
        "Verified all 80 source-rebuilt candidate pools, 720 ranks and three E/G counts per cell."
    )


def check():
    out = HERE / "native"
    check_clean_candidate()
    print(verify(out, 5))
    from importlib.util import module_from_spec, spec_from_file_location

    spec = spec_from_file_location(
        "validation", BENCH / "transition_validation/analyze.py"
    )
    hist = module_from_spec(spec)
    spec.loader.exec_module(hist)
    source = [
        r
        for r in hist.grouped_rows()
        if r["cohort"] == "default_completed" and r["arm"] in ROLES[:3]
    ]
    source += [
        dict(r, arm="differential")
        for r in read(BENCH / "search_reconstruction_round/fixed/cells.csv")
        if r["cohort"] == "default"
    ]
    source += [r for r in read(HERE / "fixed/cells.csv") if r["cohort"] == "default"]
    for row in read(out / "cells.csv"):
        (frozen,) = [
            r for r in source if r["arm"] == row["arm"] and r["query"] == row["query"]
        ]
        for label in ("pool_sha256", "hunt_evals", "second_evals", "explicit_evals"):
            assert frozen[label] == row[label], (label, row["arm"])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=("run", "check", "source"))
    p.add_argument("paths", nargs="*", type=lambda x: Path(x).resolve())
    a = p.parse_args()
    if a.action == "run":
        replay(a.paths[0], a.paths[1:])
    elif a.action == "source":
        print(json.dumps(check_source(), indent=2))
    else:
        check()
