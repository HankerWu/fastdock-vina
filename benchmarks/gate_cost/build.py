"""Build immutable sources and verify against registered binaries and CLI defaults."""

import argparse
import hashlib
import json
import os
import subprocess
import sys
import tarfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BUILDS = ROOT / "benchmarks/fork_structure/builds.json"
VERSIONS = json.loads(BUILDS.read_text())["versions"]
ROLES = {
    "official": "official",
    "parent": "parent",
    "stable": "candidate",
    "predecessor": "stable",
}
HISTORICAL_ROOTS = {
    "official": "/tmp/fd4-official-source",
    "parent": "/workspace/scratch/a0337c8bef8c/parent-src",
    "stable": "/workspace/scratch/b9702cdc7d18/candidate-src",
    "predecessor": "/workspace/scratch/a0337c8bef8c/repo",
}
OLD_BOOST = "/tmp/fastdock-ache-tools/boost"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def git(*args):
    return subprocess.check_output(["git", "-C", ROOT, *args])


def build(role, work, boost, out, jobs):
    spec = VERSIONS[ROLES[role]]
    src = work / (role + "-source")
    src.mkdir(parents=True)
    if role == "official":
        with tarfile.open(
            ROOT / "benchmarks/cumulative/source/vina-1.2.7-src.tar.xz"
        ) as archive:
            archive.extractall(src, filter="data")
        (src / "tools").mkdir()
        script = git("show", "f46aa3774f9c77503b98654ec3903fbdb1c72fc0:tools/build.py")
        (src / "tools/build.py").write_bytes(
            script.replace(b"v1.2.7-27-g3c65c0b", b"v1.2.7")
        )
    else:
        revision = spec["revision"]
        assert git("rev-parse", revision + ":src").decode().strip() == spec["src_tree"]
        payload = git("archive", revision, "src", "tools/build.py")
        subprocess.run(["tar", "-x", "-C", src], input=payload, check=True)
    wrapper = work / (role + "-cxx")
    remap = "-ffile-prefix-map=" + str(src) + "=" + HISTORICAL_ROOTS[role]
    # Reproduce both assertions' source paths and the registered RUNPATH.
    wrapper.write_text(
        "#!/usr/bin/env python3\nimport os, sys\n"
        + f"os.execv('/usr/bin/c++', ['/usr/bin/c++', {remap!r}] + "
        f"[a.replace({str(boost)!r},{OLD_BOOST!r}) for a in sys.argv[1:]])\n"
    )
    wrapper.chmod(0o755)
    cmd = [
        sys.executable,
        str(src / "tools/build.py"),
        "--cxx",
        str(wrapper),
        "--boost-prefix",
        str(boost),
        "--output-dir",
        str(work / role),
        "--jobs",
        str(jobs),
    ]
    t0 = time.monotonic()
    out.mkdir(parents=True, exist_ok=True)
    with (out / (role + ".log")).open("w") as stream:
        p = subprocess.Popen(cmd, stdout=stream, stderr=subprocess.STDOUT)
        _, status, usage = os.wait4(p.pid, 0)
        p.returncode = os.waitstatus_to_exitcode(status)
    summary = {
        "revision": spec["revision"],
        "src_tree": spec["src_tree"],
        "command": cmd,
        "remap": remap,
        "compiler_sha256": sha(Path("/usr/bin/c++").read_bytes()),
        "wall_s": time.monotonic() - t0,
        "cpu_s": usage.ru_stime + usage.ru_utime,
        "peak_rss_kib": usage.ru_maxrss,
        "returncode": p.returncode,
    }
    if not p.returncode:
        binary = work / role / "vina"
        summary["binary_sha256"] = sha(binary.read_bytes())
        summary["historical_hash_matches"] = (
            summary["binary_sha256"] == spec["binary_sha256"]
        )
        for arg, key in [
            ("--version", "version"),
            ("--help", "help_sha256"),
            ("--help_advanced", "help_advanced_sha256"),
        ]:
            data = subprocess.check_output([str(binary), arg])
            summary[key] = data.decode().strip() if key == "version" else sha(data)
        summary["help_and_version_match"] = all(
            summary[k] == spec[k]
            for k in ("version", "help_sha256", "help_advanced_sha256")
        )
    (out / (role + ".json")).write_text(json.dumps(summary, indent=2) + "\n")
    if not (
        summary.get("help_and_version_match") and summary.get("historical_hash_matches")
    ):
        raise RuntimeError(
            "Build or identity check failed: " + str(out / (role + ".json"))
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("role", choices=ROLES)
    for name in ("work", "boost", "out"):
        p.add_argument(name, type=lambda s: Path(s).resolve())
    p.add_argument("--jobs", type=int, default=2)
    build(**vars(p.parse_args()))
