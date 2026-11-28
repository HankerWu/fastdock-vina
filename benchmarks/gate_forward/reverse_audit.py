"""Independently read the original ESR1 trajectories, replay logs and PDBQTs. Uses NumPy only."""
import argparse
from collections import Counter, defaultdict
import hashlib
import json
import lzma
from pathlib import Path
import tarfile

import numpy as np

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
INPUT = BENCH / "stage_local_structure/external/inputs.tar.xz"
RAW = BENCH / "gate_intervention/raw.tar.xz"
FREE = BENCH / "proposal_fork/free"
CASE = "1X7R-1QKT-85231"


def extract(path):
    with tarfile.open(path) as tar:
        return {m.name.removeprefix("./"): tar.extractfile(m).read()
                for m in tar if m.isfile()}


def coordinates(line):
    return [float(line[k:k + 8]) for k in (30, 38, 46)]


def reference(files):
    chain_maps, metadata = [], []
    for name in ("1X7R", "1QKT"):
        meta = json.loads(files[name + "/metadata.json"])
        metadata.append(meta)
        ca = {}
        for line in files[f"{name}/{name}.pdb"].decode().splitlines():
            if (line[:6] == "ATOM  " and line[21] == meta["chain"] and
                    line[12:16].strip() == "CA" and line[16] in (" ", "A")):
                key = line[22:27], line[17:20]
                assert key not in ca
                ca[key] = np.array(coordinates(line))
        chain_maps.append(ca)
    keys = sorted(set.intersection(*[set(c) for c in chain_maps]))
    keys = [k for k in keys if all(np.linalg.norm(c[k] - m["center"]) < 14.
                                    for c, m in zip(chain_maps, metadata))]
    x, y = (np.stack([c[k] for k in keys]) for c in chain_maps)
    xc, yc = x.mean(0), y.mean(0)
    u, _, v = np.linalg.svd((x - xc).T @ (y - yc))
    proper = u @ np.diag([1, 1, np.linalg.det(u @ v)]) @ v
    assert len(x) >= 12 and abs(np.linalg.det(proper) - 1.) < 1.e-10
    ref = (np.array(metadata[0]["mapped"]) - xc) @ proper + yc
    atom_ids = [int(l[6:11]) for l in files["1X7R/ligand.pdbqt"].decode().splitlines()
                if l.startswith(("ATOM  ", "HETATM")) and l[77:].strip() not in {"H", "HD", "HS"}]
    permutation = [atom_ids.index(k) for k in metadata[0]["serial"]]
    # All raw xyz below are read in the heavy-atom PDBQT order.
    def error(xyz):
        delta = xyz[permutation] - ref
        return float(np.sqrt(np.mean(np.einsum("mij,mij->mi", delta, delta), axis=1).min()))
    return error, atom_ids, len(keys), len(ref)


def trajectory(path, error):
    workers = []
    for line in lzma.open(path, "rt"):
        f = line.rstrip().split("\t")
        if f[0] == "T":
            workers.append([])
        elif f[0] == "S":
            workers[-1].append(defaultdict(list))
        elif f[0] in ("H", "D", "M", "A"):
            workers[-1][int(f[1])][f[0]].append(f)
    near, near_count, original_saves = {}, 0, {}
    for w, events in enumerate(workers, 1):
        members = {}
        best_id, best_e = 0, float("inf")
        for step, e in enumerate(events):
            key = 10000*w + step
            hunt = e["H"][0]
            coords = np.fromstring(hunt[8], sep=" ").reshape(-1, 3) / 1000
            if error(coords) <= 2:
                near_count += 1
                if e["A"]:
                    near[key] = (hunt[3], hunt[2], [v for v in members.values()], best_id, best_e, bool(e["D"]))
            if e["D"]:
                d = e["D"][0]
                original_saves[key] = d
                state = tuple(d[2:4])
                new = {}
                for m in e["M"]:
                    ident = tuple(m[2:4])
                    if ident in members:
                        new[ident] = members[ident]
                    else:
                        assert ident == state
                        new[ident] = key
                members = new
                if float(d[2]) < best_e:
                    best_id, best_e = key, float(d[2])
    return near, near_count, original_saves


def logs(data):
    grouped = defaultdict(list)
    for line in data.decode().splitlines():
        op, *rest = line.split("\t")
        grouped[op].append(rest)
    return grouped


def published(data, serials):
    records, scores = [], []
    for line in data.decode().splitlines():
        if line.startswith("MODEL "):
            by_id = {}
        elif line.startswith("REMARK VINA RESULT:"):
            scores.append(float(line.split()[3]))
        elif line.startswith(("HETATM", "ATOM  ")):
            by_id[int(line[6:11])] = coordinates(line)
        elif line == "ENDMDL":
            records.append(np.array([by_id[k] for k in serials]))
    return records, scores


def audit():
    raw = extract(RAW)
    error, serials, nca, nmaps = reference(extract(INPUT))
    old = FREE / (CASE + "-last_trial.xz")
    near, all_near, _ = trajectory(old, error)
    actual_stages = {int(name.split("-")[1]) for name in raw
                     if name.startswith("last_trial-") and name.endswith("-native.tsv")}
    assert set(near) <= actual_stages
    base = logs(raw["last_trial-0-base.tsv"])
    baseline_bytes = raw["last_trial-0-base.pdbqt"]
    assert baseline_bytes == (FREE / (CASE + "-last_trial.pdbqt")).read_bytes()
    base_ids = [int(v[0]) for v in base["published"]]
    ref_score = float(base["score"][0][1])
    data = []
    for key, (conf, e, members, best_key, best_e, has_save) in near.items():
        assert not has_save and len(members) == 9
        label = f"last_trial-{key}-native"
        t = logs(raw[label+".tsv"])
        before = list(map(int,t["before"][0][1:]))
        assert members == before and t["hunt"][0][2] == conf and t["hunt"][0][1] == e
        assert int(t["objectives_best"][0][0]) == best_key
        assert int(t["objectives_worst"][0][0]) == before[-1]
        assert abs(float(t["objectives_best"][0][2])-best_e) < 1e-10
        hunt, auth = map(float,t["objectives_h"][0][1:])
        assert abs(hunt-float(e)) < 1e-10
        raw_h = np.array(t["hunt"][0][3:],float).reshape(-1,3)
        saved = np.array(t["saved"][0][3:],float).reshape(-1,3)
        inserted = list(map(int,t["after"][0][1:]))
        retained = next(list(map(int,v[1:])) for v in t["worker"] if int(v[0]) == key//10000)
        merged = list(map(int,t["merged"][0][1:]))
        assert all(key in stage for stage in (inserted,retained,merged))
        scores = {int(r[0]): float(r[3]) for r in t["score"]}
        assert all(float(r[2]) == ref_score for r in t["score"])
        assert all(abs(float(r[3]) - (sum(map(float,r[5:11])) - float(r[11]))) < 1e-10 for r in t["score"])
        ids = [int(v[0]) for v in sorted(t["published"],key=lambda v:int(v[1]))]
        assert ids == sorted(scores,key=scores.get)
        poses, pdb_scores = published(raw[label+".pdbqt"],serials)
        assert len(poses) == len(ids) == len(scores)
        assert max(abs(pdb_scores[i]-scores[k]) for i,k in enumerate(ids)) <= .00051
        refined = {int(r[0]): np.array(r[3:],float).reshape(-1,3) for r in t["refined"]}
        assert max(np.max(np.abs(pose - refined[k])) for k,pose in zip(ids,poses)) < .00051
        irank = ids.index(key)
        data.append(dict(id=key,hunt_A=error(raw_h),saved_A=error(saved),published_A=error(poses[irank]),
                         top1_A=error(poses[0]),common_rank=irank+1,gap=scores[key]-scores[ids[0]],
                         auth_minus_hunt=auth-hunt,auth_minus_best=auth-best_e,
                         auth_minus_tail=auth-float(t["objectives_worst"][0][2]),
                         insert_loss=sorted(set(before)-set(inserted)),
                         publication_loss=sorted(set(base_ids)-set(ids))))
    def bounds(k):
        vals=[r[k] for r in data]
        return [min(vals),float(np.median(vals)),max(vals)]
    def identities(k):
        return dict(sorted(Counter(str(tuple(r[k])) for r in data).items()))
    # Repeat the positive control using the original native D and actual replay D.
    prev=FREE/(CASE+"-stable.xz")
    older,_,native_saves=trajectory(prev,error)
    positive=[i for i,v in older.items() if v[-1]]
    assert sorted(positive)==sorted(int(p.split("-")[1]) for p in raw if p.startswith("stable-") and p.endswith("-native.tsv"))
    old_base=raw["stable-0-base.pdbqt"]
    assert old_base == (FREE/(CASE+"-stable.pdbqt")).read_bytes()
    for i in positive:
        assert raw[f"stable-{i}-native.pdbqt"] == old_base
        output = logs(raw[f"stable-{i}-native.tsv"])
        saved = output["saved"][0]
        orig = native_saves[i]
        assert saved[1:3] == orig[2:4] and int(output["save_evals"][0][0]) == int(orig[4])
        assert np.array_equal(np.rint(np.asarray(saved[3:], float) * 1000).astype(int),
                              np.fromstring(orig[8], dtype=int, sep=" "))
    return dict(source_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (old,prev,RAW,INPUT)},
                pocket_Ca=nca, symmetry_maps=nmaps, near_hunts=all_near, accepted_ids=sorted(near),
                full_pool=len(data), native_save=sum(bool(v[-1]) for v in near.values()),
                beat_auth_best=sum(r["auth_minus_best"] < 0 for r in data),
                beat_auth_tail=sum(r["auth_minus_tail"] < 0 for r in data),
                exact_auth_minus_hunt=bounds("auth_minus_hunt"),auth_minus_best=bounds("auth_minus_best"),
                auth_minus_tail=bounds("auth_minus_tail"),saved_A=bounds("saved_A"),publication_A=bounds("published_A"),
                top1_A=bounds("top1_A"),common_score_gap=bounds("gap"),common_published_ranks=dict(Counter(str(r["common_rank"]) for r in data)),
                displaced_worker_insertion_ids=identities("insert_loss"),displaced_publication_ids=identities("publication_loss"),
                old_positive_saves_identical_published=len(positive))


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    args=parser.parse_args()
    result=json.dumps(audit(),indent=2)+"\n"
    receipt=Path(__file__).with_suffix(".json")
    if args.write:
        receipt.write_text(result)
    else:
        assert receipt.read_text()==result
    print(result,end="")
