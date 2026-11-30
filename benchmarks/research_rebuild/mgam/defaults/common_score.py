"""Frozen graph/zero-U competition in the four-source native-default unions."""

import argparse
import csv
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "diagnostic"))
from study import blocks, coordinate_id, digest, error, execute, freeze_template, write


def run(a):
    source = json.loads((a.work / "freeze.json").read_text())
    diag = HERE.parent / "diagnostic/results"
    refs = {}
    for dirname, tag in (("", "crystal_local"), ("manifold", "prepared_local")):
        with (diag / dirname / "directions.csv").open() as f:
            for row in csv.DictReader(f):
                refs.setdefault(row["task"], {})[tag] = float(
                    row["local_fixed" if dirname else "local_reference_score"]
                )
    groups = []
    rows = []
    summary = []
    for task in source["tasks"]:
        k = task["task_id"]
        work = a.out / "raw" / k
        work.mkdir(parents=True, exist_ok=True)
        rec = a.work / "inputs" / task["receptor"]
        lig = a.work / "inputs" / task["ligand"]
        ref = json.loads((a.work / "inputs" / task["reference"]).read_text())
        models = {}
        for path in sorted((a.work / "raw").glob("native." + k + ".*.json")):
            receipt = json.loads(path.read_text())
            pose = path.with_suffix(".pdbqt")
            if receipt["status"] != "ok":
                continue
            assert digest(pose.read_bytes()) == receipt["pose_sha256"]
            for rank, block in enumerate(blocks(pose.read_text()), 1):
                assert freeze_template(lig.read_text()) == freeze_template(block)
                uid = coordinate_id(block)
                models[uid] = block
                groups.append(
                    dict(
                        task=k,
                        id=uid,
                        arm=receipt["arm"],
                        seed=receipt["seed"],
                        native_rank=rank,
                    )
                )
        files = []
        for uid, block in sorted(models.items()):
            f = work / (uid + ".pdbqt")
            f.write_text(block)
            files.append(f)
        flags = [
            str(task[name + "_" + c]) for name in ("center", "size") for c in "xyz"
        ]
        log = work / "score.log"
        assert execute([a.probe, "vina", rec, lig, *flags, *files], log) == 0
        vals = []
        for line in log.read_text().splitlines():
            if not line.startswith(("POSE ", "FAILED ")):
                continue
            tag, idx, rest = line.split(maxsplit=2)
            uid = files[int(idx)].stem
            r = dict(
                task=k, id=uid, status=tag, rmsd_A=error(models[uid], ref), fixed=None
            )
            if tag == "POSE":
                r["fixed"] = float(rest.split()[0])
                vals.append(r)
            rows.append(r)
        ranked = sorted(vals, key=lambda v: (v["fixed"], v["id"]))
        near = [(i, r) for i, r in enumerate(ranked, 1) if r["rmsd_A"] <= 2]
        far = [r for r in ranked if r["rmsd_A"] > 5]
        res = dict(
            task=k,
            n_unique=len(models),
            n_scored=len(ranked),
            near=len(near),
            far=len(far),
            top1_A=ranked[0]["rmsd_A"],
            oracle_A=min(r["rmsd_A"] for r in ranked),
            top_fixed=ranked[0]["fixed"],
            first_near_rank=near[0][0] if near else None,
            best_near_minus_far=near[0][1]["fixed"] - far[0]["fixed"]
            if near and far
            else None,
        )
        for name, v in refs[k].items():
            res[name + "_rank"] = 1 + sum(q["fixed"] < v for q in ranked)
            res[name + "_minus_best"] = v - ranked[0]["fixed"]
        summary.append(res)
    write(a.out / "members.csv", groups)
    write(a.out / "scores.csv", rows)
    write(a.out / "directions.csv", summary)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for k in ("probe", "work", "out"):
        p.add_argument(k, type=Path)
    a = p.parse_args()
    for k in vars(a):
        setattr(a, k, getattr(a, k).resolve())
    run(a)
