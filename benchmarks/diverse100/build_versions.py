"""Build native CLI engines from registered Git commits; retain logs and hash receipts."""

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import platform
import shlex
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time

HERE = Path(__file__).resolve().parent
REGISTRY = json.loads((HERE / "versions.json").read_text())
SCHEMA = 1


def sha(path):
    return hashlib.file_digest(path.open("rb"), "sha256").hexdigest()


def capture(cmd):
    return subprocess.check_output(cmd, text=True).strip()


def build(name, repo, work, boost, jobs, compiler):
    spec = REGISTRY["sources"][name]
    git = ["git", "-C", str(repo)]
    out = work / name
    out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="source-", dir=out) as temp:
        src = Path(temp)
        if name == "official":
            source_dir = repo / "benchmarks" / "cumulative" / "source"
            subprocess.run([sys.executable, source_dir / "verify.py"], check=True)
            with tarfile.open(source_dir / "vina-1.2.7-src.tar.xz") as archive:
                archive.extractall(src, filter="data")
            # The build harness is shared with the other engines. The upstream src tree is exact.
            driver = subprocess.check_output(
                git
                + ["show", "f46aa3774f9c77503b98654ec3903fbdb1c72fc0:tools/build.py"]
            )
            (src / "tools").mkdir()
            (src / "tools" / "build.py").write_bytes(
                driver.replace(b"v1.2.7-27-g3c65c0b", b"v1.2.7")
            )
        else:
            tree = capture(git + ["rev-parse", spec["commit"] + ":src"])
            if tree != spec["src_tree"]:
                raise ValueError(f"{name} expected {spec['src_tree']}, found {tree}")
            packed = subprocess.check_output(
                git + ["archive", spec["commit"], "src", "tools/build.py"]
            )
            subprocess.run(["tar", "-x", "-C", src], input=packed, check=True)
        wrapper = src / "cxx"
        remap = f"-ffile-prefix-map={src}={spec['source_path_map']}"
        wrapper.write_text(
            f'#!/bin/sh\nexec {shlex.quote(compiler)} {shlex.quote(remap)} "$@"\n'
        )
        wrapper.chmod(0o755)
        cmd = [
            sys.executable,
            str(src / "tools/build.py"),
            "--cxx",
            str(wrapper),
            "--output-dir",
            str(out),
            "--jobs",
            str(jobs),
        ]
        if boost:
            cmd.extend(["--boost-prefix", str(boost)])
        start = time.monotonic()
        log = out / "build.log"
        with log.open("w") as stream:
            child = subprocess.Popen(cmd, stdout=stream, stderr=subprocess.STDOUT)
            _, status, usage = os.wait4(child.pid, 0)
            child.returncode = os.waitstatus_to_exitcode(status)
        receipt = dict(
            schema=SCHEMA,
            source=name,
            revision=spec["commit"],
            src_tree=spec["src_tree"],
            compiler=capture([compiler, "--version"]).splitlines()[0],
            compiler_sha256=sha(Path(compiler)),
            build_driver_sha256=sha(src / "tools/build.py"),
            command=cmd,
            host=platform.machine(),
            build_log_sha256=sha(log),
            wall_s=time.monotonic() - start,
            cpu_s=usage.ru_utime + usage.ru_stime,
            peak_rss_kib=usage.ru_maxrss,
            returncode=child.returncode,
        )
        if not child.returncode:
            binary = out / "vina"
            receipt.update(
                binary_sha256=sha(binary), version=capture([binary, "--version"])
            )
            for arg, field in [
                ("--help", "help_sha256"),
                ("--help_advanced", "help_advanced_sha256"),
            ]:
                output = subprocess.check_output([binary, arg])
                receipt[field] = hashlib.sha256(output).hexdigest()
        (out / "build.json").write_text(json.dumps(receipt, indent=2) + "\n")
        if child.returncode:
            raise RuntimeError(f"Native build failed for {name}, see {log}")
        print(f"{name} {receipt['binary_sha256']} {binary}", flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "work",
        type=Path,
        help="External directory for source builds, executables and receipts",
    )
    p.add_argument("engines", nargs="*", help="Source IDs; default all")
    p.add_argument("--repo", type=Path, default=HERE.parents[1])
    p.add_argument(
        "--boost", type=Path, help="Boost prefix with include and lib directories"
    )
    p.add_argument("--cxx", default="c++")
    p.add_argument("--jobs", type=int, default=2)
    args = p.parse_args()
    names = args.engines or list(REGISTRY["sources"])
    unknown = set(names) - set(REGISTRY["sources"])
    if unknown:
        p.error(f"Unregistered engines {sorted(unknown)}")
    compiler = shutil.which(args.cxx)
    if not compiler:
        p.error(f"Compiler not found: {args.cxx}")
    for name in names:
        build(
            name,
            args.repo.resolve(),
            args.work.resolve(),
            args.boost.resolve() if args.boost else None,
            args.jobs,
            compiler,
        )

    # Emit a machine-specific lock without changing the published build identities.
    paths = {}
    records = []
    for profile, cfg in REGISTRY["profiles"].items():
        name = cfg["source"]
        if name not in names:
            continue
        exe = (args.work / name / "vina").resolve()
        paths[profile] = str(exe)
        records.append(
            dict(
                engine=profile,
                commit=REGISTRY["sources"][name]["commit"],
                elf_sha256=sha(exe),
                flags=" ".join(cfg["args"]),
            )
        )
    (args.work / "binaries.json").write_text(json.dumps(paths, indent=2) + "\n")
    with (args.work / "engine_lock.csv").open("w") as out:
        w = csv.DictWriter(
            out,
            fieldnames=["engine", "commit", "elf_sha256", "flags"],
            lineterminator="\n",
        )
        w.writeheader()
        w.writerows(records)


if __name__ == "__main__":
    main()
