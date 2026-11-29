"""Match passive upstream E/G logs to the native pools, including all new ligands."""

import argparse
import json
from pathlib import Path
import re
import tarfile
import tempfile

import analyze as a

FIELDS = ("hunt_evals", "second_evals", "explicit_evals")


def pack(extra, defaults):
    with tarfile.open(a.HERE / "upstream_observers.tar.xz", "w:xz") as tar:
        for group, work, stage in (
            ("extension", extra, "nominal"),
            ("frozen", defaults, "default"),
        ):
            for role in ("official", "parent"):
                for path in sorted((work / "outputs" / role / stage).iterdir()):
                    if path.suffix in (".json", ".log"):
                        tar.add(path, arcname=str(Path(group) / path.relative_to(work)))


def check():
    rows = []
    history = {
        (row["engine"], row["receptor"], row["compound"], row["seed"]): row
        for row in a.extra.rows(a.PRIOR / "upstream_counts.csv")
    }
    with tarfile.open(a.HERE / "upstream_observers.tar.xz") as observer:
        for name in ("frozen", "extension"):
            for r in a.extra.rows(a.HERE / name / "runs.csv"):
                role, stage, state, cid, seed = (
                    r[k] for k in ("engine", "stage", "receptor", "compound", "seed")
                )
                if role not in ("official", "parent"):
                    continue
                known = history[role, state, cid, seed] if name == "frozen" else None
                if name == "frozen" and stage == "nominal":
                    assert known["output_sha256"] == r["output_sha256"]
                    values = {k: int(known[k]) for k in FIELDS}
                    source = "transition_round/affinity/upstream_counts.csv"
                    cpu, wall, rss = (known[k] for k in ("cpu_s", "wall_s", "peak_rss_kib"))
                else:
                    stem = f"{name}/outputs/{role}/{stage}/{state}_{cid}_{seed}"
                    native = json.load(observer.extractfile(stem + ".json"))
                    assert native["valid"] and native["output_sha256"] == r["output_sha256"]
                    assert native["binary_sha256"] == next(
                        row["counter_sha256"] for row in history.values() if row["engine"] == role
                    )
                    log = observer.extractfile(stem + ".log").read().decode()
                    values = {}
                    for k in FIELDS:
                        hits = re.findall(r"\b" + k + r"=(\d+)\b", log)
                        assert hits and sum(map(int, hits)) == native[k]
                        values[k] = native[k]
                    source = "upstream_observers.tar.xz"
                    cpu = native["user_s"] + native["sys_s"]
                    wall, rss = native["wall_s"], native["maxrss_kib"]
                rows.append(
                    dict(
                        panel=name,
                        role=role,
                        stage=stage,
                        receptor=state,
                        compound=cid,
                        seed=seed,
                        output_sha256=r["output_sha256"],
                        **values,
                        observer_cpu_s=cpu,
                        observer_wall_s=wall,
                        observer_peak_rss_kib=rss,
                        receipt=source,
                    )
                )
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pack", nargs=2, type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.pack:
        pack(*args.pack)
    result = check()
    with tempfile.TemporaryDirectory() as t:
        out = (a.HERE if args.write else Path(t)) / "upstream_counts.csv"
        a.evaluate.write(out, result)
        if not args.write:
            assert out.read_bytes() == (a.HERE / out.name).read_bytes()
    print(f"Verified {len(result)} native pools against passively observed upstream E/G.")
