"""Recreate the immutable build identities and the new cumulative pose rows."""

import argparse
import csv
import io
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
EXT = BENCH / "transition_validation"
ROLES = ("official", "parent", "stable", "preimage", "candidate")


def read(path):
    with path.open() as h:
        return list(csv.DictReader(h))


def render():
    versions = {}
    for role in ROLES:
        r = json.loads((HERE / "builds" / (role + ".json")).read_text())
        versions[role] = {k: r[k] for k in ("revision", "src_tree", "binary_sha256")}
        versions[role]["receipt"] = str(
            (HERE / "builds" / (role + ".json")).relative_to(BENCH.parent)
        )
    versions["preimage"][
        "published_source_commit"
    ] = "b31e1cab796d955aec828ca4bd8b877b9029ea3a"
    assert versions["stable"]["src_tree"] == "eda07a749c7ddee37142e57976ff8fa509860d0c"
    rows = []
    clocks = read(EXT / "cost/cells.csv")
    accepted = json.loads((EXT / "cost/confirmation.json").read_text())
    for r in read(EXT / "comparison/summary.csv"):
        if r["target"] != "ALL" or (
            r["panel"] == "cost_confirmation" and r["cohort"] != "matched"
        ):
            continue
        names = [(r["panel"] + "_" + r["cohort"], r)]
        if r["panel"] == "prospective":
            # Two different targets provide different eligible directions.
            names = [
                (name["target"] + "_" + r["cohort"], name)
                for name in read(EXT / "comparison/summary.csv")
                if name["panel"] == r["panel"]
                and name["cohort"] == r["cohort"]
                and name["arm"] == r["arm"]
                and name["target"] != "ALL"
            ]
        for name, row in names:
            entry = dict(
                cohort=name,
                arm=row["arm"],
                target="ALL",
                scheduled=row["scheduled"],
                valid=row["valid"],
                mean_first=row["mean_first"],
                median=row["median"],
                p95=row["p95"],
                mean_best5=row["mean_best5"],
                mean_best=row["mean_best"],
                mean_regret=row["mean_regret"],
                cpu_s=row["cpu_s"],
                wall_s_sum=row["sum_job_wall_s"],
            )
            if r["panel"] == "cost_confirmation":
                entry["scheduled"] = sum(len(x) for x in accepted.values())
                ok = {
                    (direction, seed)
                    for direction, seed_data in accepted.items()
                    for seed, v in seed_data.items()
                    if v["accepted"]
                }
                jobs = [
                    z
                    for z in clocks
                    if z["arm"] == row["arm"]
                    and (z["query"] + "-" + z["receiver"], z["seed"]) in ok
                ]
                assert len(jobs) == len(ok) * 3
                entry.update(
                    cpu_s=sum(float(z["cpu_s"]) for z in jobs),
                    wall_s_sum=sum(float(z["wall_s"]) for z in jobs),
                )
            rows.append(entry)
    stream = io.StringIO()
    w = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return {
        "pose_ledger.csv": stream.getvalue(),
        "builds.json": json.dumps({"versions": versions}, indent=2) + "\n",
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    for name, s in render().items():
        if a.write:
            (HERE / name).write_text(s)
        else:
            assert (HERE / name).read_text() == s, name
