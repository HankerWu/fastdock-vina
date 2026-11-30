"""Run independently rebuilt controls and compare each returned pose on fixed 4LRH."""

import argparse
import csv
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import time
from pathlib import Path

ROLES = ("official", "parent", "stable")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def table(path, rows):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def unpack(data):
    models = []
    for segment in data.split("ENDMDL")[:-1]:
        lines = segment.strip().splitlines()
        assert lines[0].startswith("MODEL")
        result = next(s for s in lines if s.startswith("REMARK VINA RESULT:"))
        coords = {
            int(s[6:11]): tuple(float(s[k : k + 8]) for k in (30, 38, 46))
            for s in lines
            if s.startswith(("ATOM", "HETATM"))
        }
        models.append((float(result.split()[3]), coords))
    return models


def run(a):
    built = json.loads((a.build / "binaries.json").read_text())
    lock = json.loads((a.repo / "benchmarks/diverse100/versions.json").read_text())
    original = json.loads(a.archived.read_text())
    a.out.mkdir(parents=True, exist_ok=True)
    summaries, rows = [], []
    for role in ROLES:
        dest = a.out / role
        dest.mkdir(parents=True, exist_ok=True)
        work = a.build / role
        for file in ("build.json", "build.log"):
            shutil.copyfile(work / file, dest / file)
        receipt = json.loads((dest / "build.json").read_text())
        new = Path(built[role])
        old = Path(original[role])
        assert receipt["binary_sha256"] == digest(new)
        assert receipt["build_log_sha256"] == digest(dest / "build.log")
        assert receipt["src_tree"] == lock["sources"][role]["src_tree"]
        assert receipt["revision"] == lock["sources"][role]["commit"]
        expected = a.experiment / "raw" / f"nominal.FOLR1_4LRH_4LRH.{role}.410017.json"
        spec = json.loads(expected.read_text())
        assert digest(old) == spec["binary_sha256"]
        assert digest(expected.with_suffix(".pdbqt")) == spec["pose_sha256"]
        for name, sha in spec["inputs"].items():
            assert digest(a.experiment / "inputs" / name) == sha
        score_registry = {}
        for build, binary in (("rebuild", new), ("archive", old)):
            linking = subprocess.check_output(["readelf", "-d", binary], text=True)
            score_registry[build] = {
                "needed": re.findall(r"Shared library: \[([^\]]+)\]", linking),
                "version": subprocess.check_output(
                    [binary, "--version"], text=True
                ).strip(),
                "help_advanced_sha256": hashlib.sha256(
                    subprocess.check_output([binary, "--help_advanced"])
                ).hexdigest(),
            }
        assert (
            score_registry["rebuild"]["help_advanced_sha256"]
            == receipt["help_advanced_sha256"]
        )
        (dest / "cli.json").write_text(json.dumps(score_registry, indent=2) + "\n")
        scores = {}
        for build, binary in (("rebuild", new), ("archive", old)):
            output = (dest / (build + ".pdbqt")).resolve()
            cmd = [str(binary.resolve()), *spec["argv"]]
            cmd[cmd.index("--out") + 1] = str(output)
            with (dest / (build + ".log")).open("w") as f:
                start = time.perf_counter()
                proc = subprocess.Popen(
                    cmd, stdout=f, stderr=subprocess.STDOUT, cwd=a.experiment / "inputs"
                )
                _, status, usage = os.wait4(proc.pid, 0)
                proc.returncode = os.waitstatus_to_exitcode(status)
                wall = time.perf_counter() - start
            assert proc.returncode == 0
            scores[build] = unpack(output.read_text())
            (dest / (build + "-run.json")).write_text(
                json.dumps(
                    {
                        "argv": cmd,
                        "exit": proc.returncode,
                        "cpu_s": usage.ru_utime + usage.ru_stime,
                        "wall_s": wall,
                        "peak_rss_kib": usage.ru_maxrss,
                        "pose_sha256": digest(output),
                        "binary_sha256": digest(binary),
                    },
                    indent=2,
                )
                + "\n"
            )
        assert digest(dest / "archive.pdbqt") == spec["pose_sha256"]
        for i in range(max(map(len, scores.values()))):
            row = {"source": role, "rank": i + 1}
            for build, poses in scores.items():
                row[build + "_kcal_mol"] = poses[i][0] if i < len(poses) else None
            if i < len(scores["rebuild"]) and i < len(scores["archive"]):
                new_p, old_p = (scores[b][i] for b in ("rebuild", "archive"))
                assert new_p[1].keys() == old_p[1].keys()
                delta = [math.dist(x, old_p[1][j]) for j, x in new_p[1].items()]
                row.update(
                    delta_kcal_mol=new_p[0] - old_p[0],
                    max_atom_shift_A=max(delta),
                    all_atom_serial_rms_A=math.sqrt(
                        sum(x * x for x in delta) / len(delta)
                    ),
                )
            else:
                row.update(
                    delta_kcal_mol=None,
                    max_atom_shift_A=None,
                    all_atom_serial_rms_A=None,
                )
            rows.append(row)
        summaries.append(
            {
                "source": role,
                "revision": receipt["revision"],
                "src_tree": receipt["src_tree"],
                "compiler": receipt["compiler"],
                "rebuild_sha256": digest(new),
                "archived_sha256": digest(old),
                "elf_equal": digest(new) == digest(old),
                "rebuild_pool_sha256": digest(dest / "rebuild.pdbqt"),
                "archive_pool_sha256": spec["pose_sha256"],
                "pdbqt_equal": digest(dest / "rebuild.pdbqt") == spec["pose_sha256"],
                "rebuilt_models": len(scores["rebuild"]),
                "archived_models": len(scores["archive"]),
            }
        )
    table(a.out / "models.csv", rows)
    table(a.out / "summary.csv", summaries)
    inventory = {x.name: digest(x) for x in sorted((a.boost / "lib").glob("*.a"))}
    inventory["boost/version.hpp"] = digest(a.boost / "include/boost/version.hpp")
    inventory["build_versions.py"] = digest(
        a.repo / "benchmarks/diverse100/build_versions.py"
    )
    inventory["official_source_archive"] = digest(
        a.repo / "benchmarks/cumulative/source/vina-1.2.7-src.tar.xz"
    )
    (a.out / "build_inputs.json").write_text(json.dumps(inventory, indent=2) + "\n")
    print(
        "Pool comparisons",
        [(r["source"], r["pdbqt_equal"]) for r in summaries],
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for name in ("build", "archived", "repo", "boost", "experiment", "out"):
        p.add_argument("--" + name, type=Path, required=True)
    a = p.parse_args()
    run(a)
