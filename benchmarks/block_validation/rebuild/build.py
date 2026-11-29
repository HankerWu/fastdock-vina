"""Clean rebuild of all four tested executables, including the experimental bundle."""

import argparse
import hashlib
import json
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
BENCH = HERE.parents[1]
ROOT = BENCH.parent
EXP = BENCH / "round_search_nov29"
ROLES = ("official", "parent", "stable", "candidate")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def git(repo, *args):
    return subprocess.check_output(["git", "-C", repo, *args], text=True).strip()


def build(work, boost, receipts):
    work.mkdir(parents=True, exist_ok=False)
    receipts.mkdir(parents=True, exist_ok=True)
    subprocess.run([sys.executable, BENCH / "cumulative/source/verify.py"], check=True)
    expected = json.loads((HERE.parent / "KIF11/binaries.json").read_text())
    assert expected == json.loads((HERE.parent / "PDE6D/binaries.json").read_text())
    with ThreadPoolExecutor(max_workers=4) as pool:
        jobs = []
        for role in ROLES[:3]:
            jobs.append(
                pool.submit(
                    subprocess.run,
                    [
                        sys.executable,
                        BENCH / "gate_cost/build.py",
                        role,
                        work,
                        boost,
                        receipts,
                        "--jobs",
                        "1" if role in ("official", "parent") else "2",
                    ],
                    check=True,
                )
            )
        src = work / "candidate-source"
        git(ROOT, "clone", "--shared", "--no-checkout", str(ROOT), str(src))
        git(src, "sparse-checkout", "set", "src", "tools")
        git(src, "fetch", str(EXP / "candidate.bundle"), "HEAD")
        git(src, "checkout", "--detach", "FETCH_HEAD")
        spec = json.loads((EXP / "candidate-build.json").read_text())
        assert (
            git(src, "rev-parse", "HEAD") == spec["revision"]
            and git(src, "rev-parse", "HEAD:src") == spec["src_tree"]
        )
        assert not git(src, "status", "--porcelain")
        jobs.append(
            pool.submit(
                subprocess.run,
                [
                    sys.executable,
                    EXP / "build.py",
                    src,
                    work / "candidate",
                    boost,
                    receipts / "candidate.json",
                ],
                check=True,
            )
        )
        for job in jobs:
            job.result()
    stats = []
    for role in ROLES:
        meta = json.loads((receipts / f"{role}.json").read_text())
        binary = work / role / "vina"
        assert sha(binary.read_bytes()) == meta["binary_sha256"] == expected[role]
        stats.append(
            {
                "role": role,
                "revision": meta["revision"],
                "src_tree": meta["src_tree"],
                "binary_sha256": expected[role],
                "version": subprocess.check_output(
                    [binary, "--version"], text=True
                ).strip(),
                "help_sha256": sha(subprocess.check_output([binary, "--help"])),
                "help_advanced_sha256": sha(
                    subprocess.check_output([binary, "--help_advanced"])
                ),
                "build_cpu_s": meta["cpu_s"],
                "build_wall_s": meta["wall_s"],
                "peak_build_kib": meta["peak_rss_kib"],
            }
        )
    (receipts / "identity.json").write_text(json.dumps(stats, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("work", "boost", "receipts"):
        p.add_argument(name, type=lambda s: Path(s).resolve())
    build(**vars(p.parse_args()))
