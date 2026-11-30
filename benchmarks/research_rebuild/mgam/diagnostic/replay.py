"""Independently recover geometry and full-precision scores from both immutable archives."""

import argparse
import csv
import hashlib
import json
import math
import tarfile
from pathlib import Path


def atom_data(text):
    ordered = []
    xyz = {}
    for line in text.splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            ordered.append(line[6:11] + line[30:54])
            xyz[int(line[6:11])] = [float(line[i : i + 8]) for i in (30, 38, 46)]
    return hashlib.sha256("\n".join(ordered).encode()).hexdigest(), xyz


def write(path, seq):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(seq[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(seq)


def verify(raw, results):
    with (results / "scores.csv").open() as f:
        scores = {(r["task"], r["id"]): r for r in csv.DictReader(f)}
    score_deltas = []
    rms_deltas = []
    cli_deltas = []
    aggregate = []
    individual = []
    with tarfile.open(raw) as orig, tarfile.open(results / "raw.tar.xz") as new:

        def get(ar, name):
            return ar.extractfile(name).read().decode()

        spec = json.loads(get(orig, "freeze.json"))
        for task in spec["tasks"]:
            case = task["task_id"]
            prefix = "raw/" + case + "/"
            ref = json.loads(get(orig, "inputs/" + task["reference"]))

            def rms(xyz):
                return min(
                    math.sqrt(
                        sum(
                            math.dist(xyz[i], p) ** 2
                            for i, p in zip(ref["serials"], co, strict=True)
                        )
                        / len(co)
                    )
                    for co in ref["references"]
                )

            # Read the probe's actual ordered files and corresponding log; ignore summary rankings.
            args = json.loads(get(new, prefix + "score.json"))["cmd"]
            raw_ids = [Path(u).stem for u in args[10:]]
            blind = {}
            signed = {}
            for line in get(new, prefix + "score.log").splitlines():
                if not line.startswith("POSE "):
                    continue
                _, idx, fixed, _, _, _ = line.split()
                uid = raw_ids[int(idx)]
                uid2, coords = atom_data(get(new, prefix + uid + ".pdbqt"))
                assert uid == uid2
                record = scores[case, uid]
                score = float(fixed)
                geom = rms(coords)
                score_deltas.append(abs(score - float(record["fixed"])))
                rms_deltas.append(abs(geom - float(record["rmsd_A"])))
                assert record["status"] == "POSE"
                if record["role"] == "blind":
                    blind[uid] = (score, geom)
                else:
                    signed[record["role"]] = (score, geom, uid)
            assert len(raw_ids) == len(blind) + len(signed)
            for n in range(3):
                command = json.loads(get(new, prefix + f"cli{n}.json"))["cmd"]
                uid = Path(command[command.index("--pose_coordinates") + 1]).stem
                expected = float(scores[case, uid]["fixed"])
                val = float(
                    next(
                        l.split(":")[1].split()[0]
                        for l in get(new, prefix + f"cli{n}.log").splitlines()
                        if l.startswith("Estimated Free Energy")
                    )
                )
                cli_deltas.append(abs(expected - val))

            def row(bank):
                bs = sorted(bank, key=lambda uid: (blind[uid][0], uid))
                base, geo = blind[bs[0]]
                result = {
                    "task": case,
                    "n": len(bs),
                    "blind_fixed_top1_A": geo,
                    "blind_best3_A": min(blind[k][1] for k in bs[:3]),
                    "blind_best5_A": min(blind[k][1] for k in bs[:5]),
                    "blind_oracle_A": min(blind[k][1] for k in bs),
                    "best_blind_fixed": base,
                }
                for role in ("reference", "local_reference"):
                    sc, r, _ = signed[role]
                    result[role + "_A"] = r
                    result[role + "_score"] = sc
                    result[role + "_rank"] = 1 + sum(blind[k][0] < sc for k in bs)
                    result[role + "_minus_best"] = sc - base
                return result

            ids = []
            for name in orig.getnames():
                if not (
                    name.startswith("raw/nominal." + case + ".")
                    and name.endswith(".pdbqt")
                ):
                    continue
                by_rank = []
                for block in get(orig, name).split("ENDMDL")[:-1]:
                    uid, coords = atom_data(block)
                    assert uid in blind
                    rms_deltas.append(abs(blind[uid][1] - rms(coords)))
                    by_rank.append(uid)
                    ids.append(uid)
                _, _, arm, seed, _ = Path(name).name.split(".")
                result = row(by_rank)
                result.update(
                    arm=arm,
                    seed=seed,
                    reordered=min(by_rank, key=lambda k: (blind[k][0], k))
                    != by_rank[0],
                    original_top1_A=blind[by_rank[0]][1],
                )
                individual.append(result)
            assert set(ids) == set(blind)
            result = row(blind)
            result["released_models"] = len(ids)
            result["nonempty_scored"] = len(blind)
            aggregate.append(result)
    assert (
        max(rms_deltas) < 1e-10
        and max(score_deltas) < 1e-10
        and max(cli_deltas) <= 0.00051
    )
    write(results / "directions.csv", aggregate)
    write(results / "pools.csv", individual)
    outcome = dict(
        replayed_pools=len(individual),
        rows=sum(r["n"] for r in individual),
        unique_blind=sum(r["n"] for r in aggregate),
        probed_coords=len(scores),
        max_cli_abs_delta_kcal_mol=max(cli_deltas),
        max_rmsd_delta_A=max(rms_deltas),
        max_probe_log_delta=max(score_deltas),
        changed_native_winner=sum(r["reordered"] for r in individual),
        local_reference_wins_count=sum(
            r["local_reference_rank"] == 1 for r in individual
        ),
        raw_reference_wins_count=sum(r["reference_rank"] == 1 for r in individual),
    )
    (results / "verification.json").write_text(json.dumps(outcome, indent=2) + "\n")
    print(outcome)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("mgam_archive", type=Path)
    p.add_argument("results", type=Path)
    a = p.parse_args()
    verify(a.mgam_archive, a.results)
