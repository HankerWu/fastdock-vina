"""Calculate rankings from original API logs and symmetry-corrected coordinates."""

import argparse
from collections import defaultdict
import json
from pathlib import Path
import re
import sys

import numpy as np

from experiment import BENCH, ARMS, xyz
from common import atom_lines, coordinate_id, read, write

sys.path.insert(0, str(BENCH / "optimizer_transition_audit"))
from measure import reference

COMPONENTS = (
    "score",
    "lig_rec",
    "lig_flex",
    "flex_rec",
    "flex_flex",
    "lig_intra",
    "conf",
    "unbound",
)
STAGES = (
    "rigid_before",
    "rigid_after",
    "flex_before",
    "flex_after",
    "wet_before",
    "wet_after",
)


def ligand_and_side(path):
    text = path.read_text()
    lig, _, side = text.partition("BEGIN_RES")
    ligxyz = {int(l[6:11]): xyz(l) for l in atom_lines(lig)}
    sidexyz = {l[12:16].strip(): xyz(l) for l in atom_lines(side)}
    return ligxyz, sidexyz


def rmsd(coords, query, ref):
    actual = np.array([coords[i] for i in query["serial"]])
    return np.sqrt(np.square(actual - ref).sum(axis=-1).mean(axis=-1)).min()


def audit(work, out):
    rows, energies, ranked = [], [], []
    scaling = []
    raw_prior = {
        (r["query"], r["receiver"], r["id"]): r
        for r in read(BENCH / "receptor_pair_audit/results/scores.csv")
        if r["status"] == "POSE" and r["field"] == "receiver" and r["arm"] == "native"
    }
    bycell = defaultdict(list)
    costs, epas, groups, comparisons = [], [], [], []
    past = {
        (r["query"], r["receiver"], r["id"]): r
        for r in read(BENCH / "physical_reference_round/results/poses.csv")
        if r["source"] == "historical"
    }
    for case in sorted(work.glob("????-????")):
        src = json.loads((case / "inputs.json").read_text())
        qid, rid = src["query"], src["receiver"]
        q, r = [
            json.loads((work / "fixtures" / p / "preparation.json").read_text())
            for p in [qid, rid]
        ]
        ref = reference(q, r)
        ids = (case / "ids.txt").read_text().split()
        assert len(ids) == len(set(ids)) == src["n"]
        bystage = {s: [] for s in STAGES}
        scale = []
        for arm in ARMS:
            dest = case / arm
            raw = [
                l.split()
                for l in (dest / "batch.log").read_text().splitlines()
                if re.match("^[0-9a-f]{64} ", l)
            ]
            assert [v[0] for v in raw] == ids
            for uid, status, count, *data in raw:
                assert status == "ok" and len(data) == 16
                before, after = np.array(list(map(float, data))).reshape(2, -1)
                # A common zero and internal terms retained in every score.
                for x in (before, after):
                    assert abs(x[:1] - x[1:7].sum()) < 3e-8 and x[-1] == 0
                orig = case / "input" / (uid + ".pdbqt")
                assert coordinate_id(orig.read_text()) == uid
                a, _ = ligand_and_side(orig)
                b, side = ligand_and_side(dest / (uid + ".pdbqt"))
                rms0, rms1 = [rmsd(p, q, ref) for p in (a, b)]
                p = past[qid, rid, uid]
                assert abs(rms0 - float(p["rmsd"])) < 1e-10
                if arm == "rigid":
                    prior = raw_prior[qid, rid, uid]
                    assert (
                        abs(before[1] - float(prior["inter"])) < 1e-7
                        and abs(before[5] - float(prior["intra"])) < 1e-7
                    )
                    scale.append(before[0] / float(p["native"]))
                key = dict(target=q["target"], query=qid, receiver=rid, id=uid)
                for stage, x, error in (
                    ("before", before, rms0),
                    ("after", after, rms1),
                ):
                    s = arm + "_" + stage
                    bystage[s].append(dict(**key, stage=s, score=x[0], rmsd=error))
                energies.append(
                    dict(
                        **key,
                        arm=arm,
                        eg=int(count),
                        initial_rmsd=rms0,
                        final_rmsd=rms1,
                        **{"before_" + k: v for k, v in zip(COMPONENTS, before)},
                        **{"after_" + k: v for k, v in zip(COMPONENTS, after)},
                    )
                )
                if qid == "5TBM":
                    static = xyz(
                        next(
                            l
                            for l in atom_lines(
                                (work / "fixtures" / rid / "receptor.pdbqt").read_text()
                            )
                            if l[12:16].strip() == "CG2" and int(l[22:26]) == 337
                        )
                    )
                    moved = side.get("CG2", static)
                    f = q["serial"][23]
                    epas.append(
                        dict(
                            **key,
                            arm=arm,
                            initial_rmsd=rms0,
                            final_rmsd=rms1,
                            initial_C_F=np.linalg.norm(a[f] - static),
                            final_C_F=np.linalg.norm(b[f] - moved),
                            shift_ile_CG2=np.linalg.norm(moved - static),
                            shift_ligand_F=np.linalg.norm(b[f] - a[f]),
                        )
                    )
            cli = dest / "cli"
            a = atom_lines((cli / "bare.pdbqt").read_text())
            b = atom_lines((cli / (ids[0] + ".pdbqt")).read_text())
            assert a == b
            fields = next(
                l.split()
                for l in (cli / "api.log").read_text().splitlines()
                if l.startswith(ids[0])
            )
            values = np.array(list(map(float, fields[3:]))).reshape(2, 8)[1]
            native = (cli / "bare.log").read_text()
            terms = [
                "Ligand - Receptor",
                "Ligand - Flex side chains",
                "Flex   - Receptor",
                "Flex   - Flex side chains",
                "    Ligand                         ",
            ]
            for i, label in enumerate(terms, 1):
                match = re.search(re.escape(label) + r"\s*:\s*([-+.\d]+)", native)
                assert match and abs(values[i] - float(match.group(1))) <= 0.000501, (
                    case,
                    arm,
                    label,
                )
        assert max(scale) - min(scale) < 1e-7 and min(scale) > 0
        scaling.append(
            dict(query=qid, receiver=rid, min_ratio=min(scale), max_ratio=max(scale))
        )
        for receipt in (
            [case / "prepare.json"]
            + list(case.glob("*/batch.json"))
            + list(case.glob("*/cli/*.json"))
        ):
            item = json.loads(receipt.read_text())
            costs.append(
                dict(
                    query=qid,
                    receiver=rid,
                    step=str(receipt.relative_to(case)),
                    **{
                        k: item[k]
                        for k in ("returncode", "cpu_s", "wall_s", "peak_rss_kib")
                    },
                )
            )
        for stage, part in bystage.items():
            ordered = sorted(part, key=lambda row: (row["score"], row["id"]))
            for rank, row in enumerate(ordered, 1):
                ranked.append(dict(**row, rank=rank))
            first = ordered[0]
            oracle = min(x["rmsd"] for x in part)
            info = dict(
                target=q["target"],
                query=qid,
                receiver=rid,
                stage=stage,
                n=len(part),
                site=src["site"],
                n_water=len(src["waters"]),
                top1=first["rmsd"],
                winner=first["id"],
                score=first["score"],
                best3=min(x["rmsd"] for x in ordered[:3]),
                best5=min(x["rmsd"] for x in ordered[:5]),
                oracle=oracle,
                regret=first["rmsd"] - oracle,
            )
            groups.append(info)
            bycell[stage].append(info)
        lookup = {row["stage"]: row for row in groups if row["query"] == qid}
        for stage, base in (
            ("rigid_after", "rigid_before"),
            ("flex_before", "rigid_before"),
            ("flex_after", "rigid_after"),
            ("flex_after", "flex_before"),
            ("wet_after", "flex_after"),
            ("wet_after", "wet_before"),
        ):
            first, second = lookup[stage], lookup[base]
            comparisons.append(
                dict(
                    target=q["target"],
                    query=qid,
                    receiver=rid,
                    stage=stage,
                    base=base,
                    same_winner=int(first["winner"] == second["winner"]),
                    **{
                        k: first[k] - second[k]
                        for k in ("top1", "oracle", "regret", "best3", "best5")
                    },
                )
            )
    assert len(past) == 541 and len(groups) == 60 and len(energies) == 3 * len(past)
    out.mkdir(parents=True, exist_ok=True)
    for name, data in (
        ("rigid_normalization", scaling),
        ("poses", energies),
        ("ranks", ranked),
        ("cells", groups),
        ("paired", comparisons),
        (
            "costs",
            sorted(costs, key=lambda row: (row["query"], row["receiver"], row["step"])),
        ),
        ("epas1_contacts", epas),
    ):
        write(out / (name + ".csv"), data)
    for s in STAGES:
        part = bycell[s]
        x = np.array([r["top1"] for r in part])
        quantiles = dict(
            zip(
                ("q25", "median", "q75", "p90", "p95"),
                np.percentile(x, [25, 50, 75, 90, 95]),
            )
        )
        rows.append(
            dict(
                stage=s,
                n=len(part),
                mean=x.mean(),
                **quantiles,
                severe=int(sum(x > 5)),
                empty=0,
                **{
                    k: np.mean([r[k] for r in part])
                    for k in ("best3", "best5", "oracle", "regret")
                },
            )
        )
    write(out / "summary.csv", rows)
    changes = []
    for arm in ARMS:
        for name, lo, hi in (("near", 0, 2), ("middle", 2, 5), ("far", 5, np.inf)):
            part = [
                r for r in energies if r["arm"] == arm and lo < r["initial_rmsd"] <= hi
            ]
            diff = np.array([r["final_rmsd"] - r["initial_rmsd"] for r in part])
            changes.append(
                dict(
                    arm=arm,
                    initial=name,
                    n=len(part),
                    to_near=sum(r["final_rmsd"] <= 2 for r in part),
                    to_far=sum(r["final_rmsd"] > 5 for r in part),
                    mean_rmsd_delta=diff.mean(),
                    median_rmsd_delta=np.median(diff),
                    explicit_score_increased=sum(
                        r["after_score"] > r["before_score"] for r in part
                    ),
                    optimizer_EG=sum(r["eg"] for r in part),
                )
            )
    write(out / "movement.csv", changes)
    partition = []
    for query in sorted(set(r["query"] for r in energies)):
        by_uid = {(r["arm"], r["id"]): r for r in energies if r["query"] == query}
        ds = []
        for (arm, uid), r in by_uid.items():
            if arm == "rigid":
                f = by_uid["flex", uid]
                ds.append(
                    f["before_lig_rec"] + f["before_lig_flex"] - r["before_lig_rec"]
                )
        partition.append(
            dict(query=query, minimum=min(ds), median=np.median(ds), maximum=max(ds))
        )
    write(out / "partition.csv", partition)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("out", type=Path)
    audit(**vars(p.parse_args()))
