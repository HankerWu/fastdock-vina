"""Re-run the same 28 upstream affinity commands with passive telemetry, then verify their pools."""

import argparse
import json
from pathlib import Path
import re
import subprocess
import tarfile
import tempfile
from keap1_assay import DIR, extra, old, run, evaluate

FIELDS = ("hunt_evals", "second_evals", "explicit_evals")


def log_counts(blob):
    result = {}
    for field in FIELDS:
        hits = re.findall(rb"\b" + field.encode() + rb"=(\d+)", blob)
        assert len(hits) == (1 if field == "explicit_evals" else 2)
        result[field] = sum(map(int, hits))
    return result


def execute(binaries):
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        old.extract(DIR / "raw.tar.xz", work)
        results = []
        with tarfile.open(DIR / "observers.tar.xz", "w:xz") as arc:
            for arm in ("official", "parent"):
                source = binaries / arm / "vina"
                for meta in sorted((work / "outputs" / arm / "nominal").glob("*.json")):
                    r = json.loads(meta.read_text())
                    cmd = r["command"]
                    cmd[0] = str(source)
                    outfile = work / (arm + "-" + meta.stem + ".pdbqt")
                    cmd[cmd.index("--out") + 1] = str(outfile)
                    log = outfile.with_suffix(".log")
                    with log.open("wb") as fd:
                        subprocess.run(
                            cmd,
                            cwd=work,
                            stdout=fd,
                            stderr=subprocess.STDOUT,
                            check=True,
                        )
                    digest = run.digest(outfile)
                    assert digest == r["output_sha256"]
                    results.append(
                        dict(
                            key=outfile.stem,
                            role=arm,
                            seed=r["seed"],
                            compound=r["compound"],
                            observer_sha256=run.digest(source),
                            output_sha256=digest,
                            **log_counts(log.read_bytes()),
                        )
                    )
                    for f in (outfile, log):
                        arc.add(f, arcname=f.name)
        evaluate.write(DIR / "upstream_counts.csv", results)


def check():
    certified = extra.rows(DIR / "upstream_counts.csv")
    raw = {
        (r["engine"], r["seed"], r["compound"]): r["output_sha256"]
        for r in extra.rows(DIR / "runs.csv")
        if r["engine"] in ("official", "parent")
    }
    assert len(certified) == len(raw) == 28
    with tarfile.open(DIR / "observers.tar.xz") as tar:
        from hashlib import sha256

        for r in certified:
            assert (
                raw[r["role"], r["seed"], r["compound"]]
                == r["output_sha256"]
                == sha256(tar.extractfile(r["key"] + ".pdbqt").read()).hexdigest()
            )
            assert all(
                int(r[k]) == v
                for k, v in log_counts(
                    tar.extractfile(r["key"] + ".log").read()
                ).items()
            )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--observers", type=lambda v: Path(v).resolve())
    a = p.parse_args()
    if a.observers:
        execute(a.observers)
    check()
