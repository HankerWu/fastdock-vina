"""Evaluate frozen blind rigid transforms and native endpoints in the receiver frame."""

import argparse
import csv
import gzip
import hashlib
import io
import itertools
import json
import math
import sys
import tarfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "mgam_independent"))
from replay import IDS, SEEDS, crystal, frame

ARMS = ("anchor", "uniform")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path, records):
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(buffer, fieldnames=list(records[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
    data = buffer.getvalue().encode()
    path.write_bytes(gzip.compress(data, mtime=0) if path.suffix == ".gz" else data)


def atoms(text, serials):
    xyz = {}
    for line in text.splitlines():
        if not line.startswith(("ATOM  ", "HETATM")) or line.split()[-1] in (
            "HD",
            "HS",
            "H",
        ):
            continue
        s = int(line[6:11])
        if s in xyz:
            raise ValueError(
                "multiple models or repeated heavy atom in one start/endpoint"
            )
        xyz[s] = [float(line[o : o + 8]) for o in (30, 38, 46)]
    if set(xyz) != set(serials):
        raise ValueError("chemical-graph atom serial set differs")
    return np.array([xyz[k] for k in serials])


def rmsd(coords, references):
    """No translation/rotation fitting of the ligand to the experimental poses."""
    delta = coords[:, None, :, :] - references[None, :, :, :]
    return np.sqrt((delta**2).sum(-1).mean(-1)).min(axis=1)


def frozen_inputs(work):
    """Ensure all scheduled outputs have been finalized before loading any reference."""
    cases = {}
    for src, dst, seed, arm in itertools.product(IDS, IDS, SEEDS, ARMS):
        task = f"MGAM_{src}_{dst}"
        folder = work / task / str(seed) / arm
        native_path = folder / "native.json"
        native = json.loads(native_path.read_text())
        assert len(native) == 8 and sorted(r["index"] for r in native) == list(range(8))
        for r in native:
            i = r["index"]
            assert (folder / f"start-{i}.pdbqt").is_file()
            if r["returncode"] == 0 and r.get("score") is not None:
                assert (folder / f"end-{i}.pdbqt").is_file()
        assert (folder / "poses.npz").is_file()
        cases[(src, dst, seed, arm)] = (
            folder,
            sorted(native, key=lambda r: r["index"]),
        )
    assert len(cases) == 16
    return cases


def run(work, out):
    cases = frozen_inputs(work)
    with tarfile.open(HERE.parent / "raw.tar.xz") as src:
        data = {
            m.name: src.extractfile(m).read()
            for m in src.getmembers()
            if m.isfile() and not m.name.startswith("raw/")
        }
    tasks = {t["task_id"]: t for t in json.loads(data["freeze.json"])["tasks"]}
    ligands = {p: crystal(data, p)[0] for p in IDS}
    frames = {}
    for a, b in itertools.product(IDS, repeat=2):
        if a == b:
            frames[a, b] = (np.eye(3), np.zeros(3))
        else:
            saved = json.loads(data[f"inputs/MGAM_{a}_{b}.alignment.json"])
            frames[a, b] = frame(ligands[a], ligands[b], saved)[:2]
    raw = []
    endpoints = []
    cells = []
    receipts = []
    for (src, dst, seed, arm), (folder, native) in cases.items():
        task = f"MGAM_{src}_{dst}"
        ident = dict(task=task, seed=seed, arm=arm)
        maps = ligands[src]["maps"]
        serials = sorted(maps[0])
        g, t = frames[src, dst]
        ref = np.array([np.array([m[k] for k in serials]) @ g + t for m in maps])
        coords = atoms(
            data[f"inputs/complexes/MGAM/{src}/ligand.pdbqt"].decode(), serials
        )
        with np.load(folder / "poses.npz") as arr:
            rot, shift, coarse, retained = (
                arr[k] for k in ("rotations", "translations", "coarse", "retained")
            )
        assert (
            rot.shape == (512, 3, 3)
            and shift.shape == (512, 3)
            and coarse.shape == (512,)
            and retained.shape == (8,)
        )
        assert (
            np.isfinite(coarse).all()
            and len(set(retained)) == 8
            and (retained >= 0).all()
            and (retained < 512).all()
        )
        np.testing.assert_allclose(
            rot @ rot.transpose(0, 2, 1),
            np.broadcast_to(np.eye(3), rot.shape),
            atol=1e-8,
            rtol=0,
        )
        np.testing.assert_allclose(np.linalg.det(rot), 1, atol=1e-8, rtol=0)
        poses = coords @ rot.transpose(0, 2, 1) + shift[:, None, :]
        generation = json.loads((folder / "generation.json").read_text())
        assert (
            all(generation[k] == ident[k] for k in ident)
            and generation["accepted"] == 512
            and generation["retained"] == 8
        )
        assert all(
            generation["input_sha256"][k]
            == hashlib.sha256(data["inputs/" + tasks[task][k]]).hexdigest()
            for k in ("ligand", "receptor")
        )
        box = np.array([tasks[task]["center_" + c] for c in "xyz"])
        half = np.array([tasks[task]["size_" + c] / 2 for c in "xyz"])
        assert np.all(np.abs(poses - box) <= half + 1e-9)
        greedy = []
        for j in np.argsort(coarse, kind="stable"):
            if all(
                np.linalg.norm(poses[k] - poses[j]) / math.sqrt(len(serials)) >= 1.5
                for k in greedy
            ):
                greedy.append(int(j))
                if len(greedy) == 8:
                    break
        np.testing.assert_array_equal(greedy, retained)
        errors = rmsd(poses, ref)
        assert np.isfinite(errors).all()
        picks = {int(j): k for k, j in enumerate(retained)}
        raw.extend(
            dict(
                **ident,
                proposal=j,
                geometric_score=coarse[j],
                rmsd_A=errors[j],
                retained_index=picks.get(j),
            )
            for j in range(512)
        )
        successful = [
            row["index"]
            for row in native
            if row["returncode"] == 0
            and (folder / f"end-{row['index']}.pdbqt").exists()
        ]
        sc_meta = dict(cpu_s=0, wall_s=0, peak_rss_kib=0)
        scores = {}
        if successful:
            sc_meta = json.loads((folder / "score_process.json").read_text())
            assert (
                sc_meta["log_sha256"] == digest(folder / "score.log")
                and sc_meta["returncode"] == 0
            )
            for line in (folder / "score.log").read_text().splitlines():
                words = line.split()
                if words and words[0] == "POSE":
                    scores[successful[int(words[1])]] = float(words[2])
        kept = []
        for row in native:
            i = row["index"]
            j = int(retained[i])
            start = folder / f"start-{i}.pdbqt"
            assert (
                digest(start) == row["start_sha256"]
                and digest(folder / f"local-{i}.log") == row["log_sha256"]
            )
            assert (
                row["executable_sha256"]
                == "7e4628dbde385430af9ba56dd80c9c3384fa75744018517c350cc10f0f985615"
            )
            x = atoms(start.read_text(), serials)
            delta = float(np.max(np.abs(x - poses[j])))
            assert delta <= 0.000501, (
                f"serialized start does not match preserved transform: {folder} {i}: {delta}"
            )
            e0 = float(rmsd(x[None, :, :], ref)[0])
            end = folder / f"end-{i}.pdbqt"
            e1 = None
            if end.exists() and end.stat().st_size and row["returncode"] == 0:
                e1 = float(rmsd(atoms(end.read_text(), serials)[None, :, :], ref)[0])
            assert row["end_sha256"] == (digest(end) if end.is_file() else None)
            score = row.get("score")
            assert score == scores.get(i)
            ok = e1 is not None and score is not None and math.isfinite(score)
            kept.append(
                dict(
                    **ident,
                    retained_index=i,
                    proposal=j,
                    coarse=coarse[j],
                    proposed_A=errors[j],
                    serialized_start_A=e0,
                    max_abs_serialization_A=delta,
                    endpoint_A=e1,
                    fixed_U0_score=score,
                    valid=int(ok),
                    returncode=row["returncode"],
                    native_cpu_s=row["cpu_s"],
                    native_wall_s=row["wall_s"],
                    native_peak_rss_kib=row["peak_rss_kib"],
                    start_sha256=digest(start),
                    endpoint_sha256=digest(end) if end.is_file() else None,
                )
            )
        ranked = sorted(
            (r for r in kept if r["valid"]),
            key=lambda r: (r["fixed_U0_score"], r["retained_index"]),
        )
        rank_ids = {r["retained_index"]: i for i, r in enumerate(ranked, 1)}
        for r in kept:
            r["fixed_rank"] = rank_ids.get(r["retained_index"])
        endpoints.extend(kept)
        es = [r["endpoint_A"] for r in ranked]
        cell = dict(
            **ident,
            generated=512,
            generated_hits_le2=int(np.sum(errors <= 2)),
            generated_oracle_A=min(errors),
            coarse_top1_A=errors[int(np.argmin(coarse))],
            retained=8,
            retained_oracle_A=min(r["serialized_start_A"] for r in kept),
            retained_hits_le2=sum(r["serialized_start_A"] <= 2 for r in kept),
            proposal_trials=generation["attempted"],
            generation_cpu_s=generation["cpu_s"],
            generation_wall_s=generation["wall_s"],
            native_attempts=8,
            fixed_score_points=len(scores),
            fixed_scoring_cpu_s=sc_meta["cpu_s"],
            fixed_scoring_wall_s=sc_meta["wall_s"],
            fixed_scoring_peak_RSS_KiB=sc_meta["peak_rss_kib"],
            valid=len(ranked),
            empty=int(not es),
            native_CPU_s=sum(r["native_cpu_s"] for r in kept),
            native_wall_s=sum(r["native_wall_s"] for r in kept),
            native_peak_RSS_KiB=max(r["native_peak_rss_kib"] for r in kept),
        )
        cell.update(
            top1_A=es[0] if es else None,
            best3_A=min(es[:3]) if es else None,
            best5_A=min(es[:5]) if es else None,
            oracle_A=min(es) if es else None,
            regret_A=es[0] - min(es) if es else None,
            severe_gt5=int(es[0] > 5) if es else None,
            top1_hits_le2=int(es[0] <= 2) if es else None,
            endpoint_hits_le2=sum(e <= 2 for e in es),
        )
        cells.append(cell)
        receipts.append(
            dict(
                **ident,
                generation_sha256=digest(folder / "generation.json"),
                transforms_sha256=digest(folder / "poses.npz"),
                native_sha256=digest(folder / "native.json"),
            )
        )
    paired = []
    for src, dst, seed in itertools.product(IDS, IDS, SEEDS):
        task = f"MGAM_{src}_{dst}"
        pair = {c["arm"]: c for c in cells if c["task"] == task and c["seed"] == seed}
        record = dict(task=task, seed=seed)
        for k in (
            "generated_oracle_A",
            "retained_oracle_A",
            "top1_A",
            "oracle_A",
            "regret_A",
        ):
            a, b = (pair[arm][k] for arm in ARMS)
            record["anchor_minus_uniform_" + k] = (
                (a - b) if a is not None and b is not None else None
            )
        paired.append(record)
    summary = []
    for arm in ARMS:
        for cohort in ("all", "cognate", "cross"):
            group = [
                c
                for c in cells
                if c["arm"] == arm
                and (
                    cohort == "all"
                    or (c["task"].split("_")[1] == c["task"].split("_")[2])
                    == (cohort == "cognate")
                )
            ]
            nonempty = [c for c in group if c["valid"]]
            row = dict(
                arm=arm,
                cohort=cohort,
                planned_cells=len(group),
                nonempty=len(nonempty),
                generated=sum(c["generated"] for c in group),
                retained=sum(c["retained"] for c in group),
                native_attempts=sum(c["native_attempts"] for c in group),
                valid_endpoints=sum(c["valid"] for c in group),
                proposal_trials=sum(c["proposal_trials"] for c in group),
                fixed_score_points=sum(c["fixed_score_points"] for c in group),
                fixed_scoring_cpu_s=sum(c["fixed_scoring_cpu_s"] for c in group),
                fixed_scoring_wall_s=sum(c["fixed_scoring_wall_s"] for c in group),
                fixed_scoring_peak_RSS_KiB=max(
                    c["fixed_scoring_peak_RSS_KiB"] for c in group
                ),
                generation_cpu_s=sum(c["generation_cpu_s"] for c in group),
                generation_wall_s=sum(c["generation_wall_s"] for c in group),
                native_CPU_s=sum(c["native_CPU_s"] for c in group),
                native_wall_s=sum(c["native_wall_s"] for c in group),
                native_peak_RSS_KiB=max(c["native_peak_RSS_KiB"] for c in group),
                generated_cells_le2=sum(c["generated_oracle_A"] <= 2 for c in group),
                retained_cells_le2=sum(c["retained_oracle_A"] <= 2 for c in group),
                endpoint_cells_le2=sum(c["oracle_A"] <= 2 for c in nonempty),
                top1_hits=sum(c["top1_hits_le2"] for c in nonempty),
                severe=sum(c["severe_gt5"] for c in nonempty),
            )
            for k in (
                "generated_oracle_A",
                "coarse_top1_A",
                "retained_oracle_A",
                "top1_A",
                "best3_A",
                "best5_A",
                "oracle_A",
                "regret_A",
            ):
                values = [c[k] for c in group if c[k] is not None]
                row["mean_" + k] = float(np.mean(values)) if values else None
            for q in (25, 50, 75, 90, 95):
                row[f"p{q}_top1_A"] = (
                    float(np.percentile([c["top1_A"] for c in nonempty], q))
                    if nonempty
                    else None
                )
            summary.append(row)
    assert (
        len(raw) == 8192
        and len(endpoints) == 128
        and len(cells) == 16
        and len(paired) == 8
    )
    out.mkdir(exist_ok=True, parents=True)
    for name, records in (
        ("proposals.csv.gz", raw),
        ("endpoints.csv", endpoints),
        ("cells.csv", cells),
        ("paired.csv", paired),
        ("summary.csv", summary),
        ("receipt_hashes.csv", receipts),
    ):
        write(out / name, records)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    run(a.work, a.out)
