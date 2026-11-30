"""Rebuild MGAM graph and protein-frame references from the sealed deposits."""

import argparse
import csv
import gzip
import hashlib
import io
import itertools
import json
import math
import statistics
import tarfile
from pathlib import Path

import gemmi
import numpy as np
from rdkit import Chem
from scipy.spatial.distance import cdist

IDS = ("3L4U", "3L4W")
ARMS = ("official", "parent", "stable", "halton", "iid")
SEEDS = (410017, 410029)
TOL = 2e-9


def xyz(line):
    return [float(line[i : i + 8]) for i in (30, 38, 46)]


def sha(data):
    return hashlib.sha256(data).hexdigest()


def volume(coords, center, neighbors):
    points = np.array([coords[v] for v in neighbors])
    origin = points[-1] if len(points) == 4 else coords[center]
    return float(np.linalg.det(points[:3] - origin))


def crystal(data, pdb):
    folder = "inputs/complexes/MGAM/" + pdb + "/"
    meta = json.loads(data[folder + "metadata.json"])
    pdb_lines = gzip.decompress(data["cache/" + pdb + ".pdb.gz"]).decode().splitlines()
    het = {
        l[12:16].strip(): xyz(l)
        for l in pdb_lines
        if l.startswith("HETATM")
        and l[17:27] == meta["deposition_ligand_id"]
        and l[76:78].strip() not in ("H", "D")
        and l[16] == " "
    }
    assert len(het) == meta["heavy_atoms"]
    ca = {
        l[22:27].strip() + ":" + l[17:20].strip(): xyz(l)
        for l in pdb_lines
        if l.startswith("ATOM")
        and l[21] == meta["chain"]
        and l[12:16].strip() == "CA"
        and l[16] in " A"
    }
    ccd = gemmi.cif.read_string(
        data["cache/" + meta["component"] + ".cif"].decode()
    ).sole_block()
    # Use the deposited atom geometry + CCD heavy bond and charge records. Map
    # these experimental atoms into the query via the SMILES-order PDBQT remark.
    atom_rows = ccd.find(
        "_chem_comp_atom.", ["atom_id", "type_symbol", "charge", "pdbx_stereo_config"]
    )
    bond_rows = ccd.find("_chem_comp_bond.", ["atom_id_1", "atom_id_2", "value_order"])
    mol = Chem.RWMol()
    order = []
    ids = {}
    declared = {}
    for name, element, charge, stereo in atom_rows:
        if name in het:
            atom = Chem.Atom(element.title())
            atom.SetFormalCharge(int(charge))
            ids[name] = mol.AddAtom(atom)
            order.append(name)
            if stereo in ("R", "S"):
                declared[name] = stereo
    assert len(order) == len(het) == len(set(order))
    kinds = dict(
        SING=Chem.BondType.SINGLE, DOUB=Chem.BondType.DOUBLE, TRIP=Chem.BondType.TRIPLE
    )
    for a, b, t in bond_rows:
        if a in ids and b in ids:
            mol.AddBond(ids[a], ids[b], kinds[t])
    mol = mol.GetMol()
    Chem.SanitizeMol(mol)
    conf = Chem.Conformer(len(order))
    for i, atom in enumerate(order):
        conf.SetAtomPosition(i, het[atom])
    mol.AddConformer(conf)
    Chem.AssignStereochemistryFrom3D(mol)
    # CIP priorities use accurate CIP ranking independently of matching indices.
    from rdkit.Chem import rdCIPLabeler

    legacy = {
        a.GetIdx(): a.GetProp("_CIPCode")
        for a in mol.GetAtoms()
        if a.HasProp("_CIPCode")
    }
    rdCIPLabeler.AssignCIPLabels(mol)
    measured = {
        name: mol.GetAtomWithIdx(ids[name]).GetProp("_CIPCode") for name in declared
    }
    lig = data[folder + "ligand.pdbqt"].decode().splitlines()
    (smiles,) = [
        x.split(maxsplit=2)[2]
        for x in lig
        if x.startswith("REMARK SMILES ") and " IDX " not in x
    ]
    query = Chem.MolFromSmiles(smiles)
    index = {}
    for l in lig:
        if l.startswith("REMARK SMILES IDX "):
            values = list(map(int, l.split()[3:]))
            index.update(zip(values[::2], values[1::2], strict=True))
    assert len(index) == query.GetNumAtoms() == len(order) and len(
        set(index.values())
    ) == len(index)
    assert Chem.GetFormalCharge(query) == Chem.GetFormalCharge(mol) == meta["charge"]
    # Reverse direction of the primary implementation: crystal atom index -> query index.
    matches = query.GetSubstructMatches(
        mol, uniquify=False, useChirality=True, maxMatches=10001
    )
    assert 0 < len(matches) < 10001 and all(len(set(m)) == len(order) for m in matches)
    maps = [{index[j + 1]: het[order[i]] for i, j in enumerate(m)} for m in matches]
    refs = json.loads(data[folder + "reference.json"])
    serials = refs["serials"]
    assert set(serials) == set(index.values())
    array = np.array([[m[s] for s in serials] for m in maps])
    assert sorted(x.tobytes() for x in array) == sorted(
        x.tobytes() for x in np.asarray(refs["references"])
    )
    center = np.mean(list(het.values()), axis=0)
    np.testing.assert_allclose(center, meta["center"], atol=1e-10, rtol=0)
    assert len(matches) == 1, "additional mappings require per-map chirality checks"
    by_name = {n: index[matches[0][i] + 1] for i, n in enumerate(order)}
    lig_xyz = {int(l[6:11]): xyz(l) for l in lig if l.startswith(("ATOM  ", "HETATM"))}
    start = {n: lig_xyz[by_name[n]] for n in order}
    query_cip = Chem.Mol(query)
    rdCIPLabeler.AssignCIPLabels(query_cip)
    q_cip = {
        n: query_cip.GetAtomWithIdx(matches[0][ids[n]]).GetProp("_CIPCode")
        for n in declared
    }
    assert q_cip == measured
    icoords = {}
    for n, xx, yy, zz in ccd.find(
        "_chem_comp_atom.",
        [
            "atom_id",
            "pdbx_model_Cartn_x_ideal",
            "pdbx_model_Cartn_y_ideal",
            "pdbx_model_Cartn_z_ideal",
        ],
    ):
        if n in het:
            icoords[n] = list(map(float, (xx, yy, zz)))
    centers = []
    sulf = {}
    for name in declared:
        neighbors = sorted(
            order[a.GetIdx()] for a in mol.GetAtomWithIdx(ids[name]).GetNeighbors()
        )
        vols = {
            key: volume(co, name, neighbors)
            for key, co in (
                ("deposited", het),
                ("ccd_ideal", icoords),
                ("prepared_input", start),
            )
        }
        assert min(abs(v) for v in vols.values()) > 0.1
        assert all(np.sign(v) == np.sign(vols["deposited"]) for v in vols.values())
        centers.append(
            (by_name[name], [by_name[n] for n in neighbors], np.sign(vols["deposited"]))
        )
        if name == "SAV":
            sulf = dict(
                neighbors=neighbors,
                signed_volumes_A3=vols,
                legacy_CIP=legacy.get(ids[name]),
                prepared_graph_CIP=q_cip[name],
            )
    return dict(maps=maps, center=center, ca=ca, stereo=centers), dict(
        component=meta["component"],
        charge=meta["charge"],
        heavy_atoms=len(het),
        complete_graph_mappings=len(maps),
        ccd_stereo=declared,
        crystal_CIP=measured,
        sulfur_detail=sulf,
        ccd_stereo_mismatches={
            n: [declared[n], measured[n]]
            for n in declared
            if declared[n] != measured[n]
        },
    )


def frame(src, dst, archived):
    # Here author residue IDs agree for all local conserved CA; recompute the
    # common 14 Å neighborhood from raw PDB coordinates, never read its pairs.
    same = set(src["ca"]) & set(dst["ca"])
    keys = sorted(
        i
        for i in same
        if np.linalg.norm(src["ca"][i] - src["center"]) < 14
        and np.linalg.norm(dst["ca"][i] - dst["center"]) < 14
    )
    assert set((k, k) for k in keys) == set(map(tuple, archived["pairs"]))
    x, y = (
        np.array([src["ca"][k] for k in keys]),
        np.array([dst["ca"][k] for k in keys]),
    )
    a, b = x.mean(axis=0), y.mean(axis=0)
    # Horn's unit quaternion using the leading eigenvector; no ligand alignment.
    cov = (x - a).T @ (y - b)
    tr = np.trace(cov)
    z = np.array([cov[1, 2] - cov[2, 1], cov[2, 0] - cov[0, 2], cov[0, 1] - cov[1, 0]])
    mat = np.empty((4, 4))
    mat[0, 0] = tr
    mat[0, 1:] = z
    mat[1:, 0] = z
    mat[1:, 1:] = cov + cov.T - tr * np.eye(3)
    _, v = np.linalg.eigh(mat)
    w, i, j, k = v[:, -1]
    rot = np.array(
        [
            [1 - 2 * (j * j + k * k), 2 * (i * j - k * w), 2 * (i * k + j * w)],
            [2 * (i * j + k * w), 1 - 2 * (i * i + k * k), 2 * (j * k - i * w)],
            [2 * (i * k - j * w), 2 * (j * k + i * w), 1 - 2 * (i * i + j * j)],
        ]
    ).T
    trans = b - a @ rot
    rms = np.linalg.norm(x @ rot + trans - y) / math.sqrt(len(x))
    delta = np.linalg.norm(src["center"] @ rot + trans - dst["center"])
    np.testing.assert_allclose(rot, archived["rotation"], atol=1e-11, rtol=0)
    np.testing.assert_allclose(trans, archived["translation"], atol=1e-10, rtol=0)
    np.testing.assert_allclose(
        [rms, delta],
        [archived["c_alpha_rmsd"], archived["transformed_centroid_displacement"]],
        atol=1e-11,
        rtol=0,
    )
    return (
        rot,
        trans,
        dict(
            raw_CA_count=len(keys),
            ca_RMSD_A=rms,
            determinant=np.linalg.det(rot),
            mapped_centroid_separation_A=delta,
        ),
    )


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def check(directory):
    inventory = json.loads((directory / "inventory.json").read_text())
    archive = (directory / "raw.tar.xz").read_bytes()
    assert sha(archive) == inventory["archive_sha256"]
    with tarfile.open(fileobj=io.BytesIO(archive), mode="r:xz") as tf:
        data = {m.name: tf.extractfile(m).read() for m in tf.getmembers() if m.isfile()}
    assert {k: sha(v) for k, v in data.items()} == inventory["files"]
    freeze = json.loads(data["freeze.json"])
    assert all(sha(data[n]) == h for n, h in freeze["sha256"].items())
    ligands = {}
    graphs = {}
    frames = {}
    transforms = {}
    for pdb in IDS:
        ligands[pdb], graphs[pdb] = crystal(data, pdb)
    for src, dst in itertools.product(IDS, repeat=2):
        if src == dst:
            transforms[src, dst] = (np.eye(3), np.zeros(3))
            continue
        name = f"MGAM_{src}_{dst}"
        rot, trans, frames[name] = frame(
            ligands[src],
            ligands[dst],
            json.loads(data[f"inputs/{name}.alignment.json"]),
        )
        transforms[src, dst] = rot, trans
        r = json.loads(data[f"inputs/{name}.reference.json"])
        for m, stored in zip(ligands[src]["maps"], r["references"], strict=True):
            np.testing.assert_allclose(
                np.array([m[s] for s in r["serials"]]) @ rot + trans,
                stored,
                atol=1e-10,
                rtol=0,
            )
    ranks = rows(directory / "results/ranks.csv")
    cells = rows(directory / "results/cells.csv")
    summaries = rows(directory / "results/summary.csv")

    def key(r):
        return (r["task_id"], r["engine"], int(r["seed"]))

    all_ranks = {(*key(r), int(r["rank"])): r for r in ranks}
    all_cells = {key(r): r for r in cells}
    assert len(all_ranks) == len(ranks) and len(all_cells) == len(cells) == 40
    contacts = {}
    for pdb in IDS:
        path = f"inputs/complexes/MGAM/{pdb}/receptor.pdbqt"
        contacts[pdb] = np.array(
            [
                xyz(l)
                for l in data[path].decode().splitlines()
                if l.startswith(("ATOM  ", "HETATM"))
                and l.split()[-1] not in {"H", "HD", "HS"}
            ]
        )
    new_cells = []
    err = []
    contacts_err = []
    n_modes = 0
    stereo_checks = 0
    seen_keys = set()
    engine_hashes = {
        r["engine"]: r["elf_sha256"]
        for r in rows(directory.parents[1] / "diverse100/engine_lock.csv")
    }
    candidate = json.loads((directory.parent / "native/build.json").read_text())[
        "candidate_elf_sha256"
    ]
    engine_hashes.update(iid=candidate, halton=candidate)
    for src, dst, arm, seed in itertools.product(IDS, IDS, ARMS, SEEDS):
        task = f"MGAM_{src}_{dst}"
        prefix = f"raw/nominal.{task}.{arm}.{seed}"
        receipt = json.loads(data[prefix + ".json"])
        assert (
            receipt["task"]["task_id"] == task
            and receipt["arm"] == arm
            and receipt["seed"] == seed
            and receipt["status"] == "ok"
        )
        assert (
            sha(data[prefix + ".log"]) == receipt["log_sha256"]
            and sha(data[prefix + ".pdbqt"]) == receipt["pose_sha256"]
        )
        assert all(sha(data["inputs/" + k]) == v for k, v in receipt["inputs"].items())
        assert receipt["binary_sha256"] == engine_hashes[arm]
        argv = receipt["argv"]
        for f, v in {
            "--ligand": f"complexes/MGAM/{src}/ligand.pdbqt",
            "--receptor": f"complexes/MGAM/{dst}/receptor.pdbqt",
            "--seed": str(seed),
            "--cpu": "1",
            "--max_evals": "12000",
            "--exhaustiveness": "3",
        }.items():
            assert argv[argv.index(f) + 1] == v
        if arm in ("iid", "halton"):
            assert argv[argv.index("--absolute_starts") + 1] == arm
        else:
            assert "--absolute_starts" not in argv
        rot, trans = transforms[src, dst]
        maps = ligands[src]["maps"]
        serials = sorted(maps[0])
        refs = [np.array([m[s] for s in serials]) @ rot + trans for m in maps]
        metrics = []
        for chunk in data[prefix + ".pdbqt"].decode().split("ENDMDL"):
            lines = chunk.splitlines()
            atoms = {
                int(l[6:11]): xyz(l)
                for l in lines
                if l.startswith(("ATOM  ", "HETATM"))
                and l.split()[-1] not in {"HD", "HS", "H"}
            }
            if not atoms:
                continue
            assert set(atoms) == set(serials)
            for center, neighbors, sign in ligands[src]["stereo"]:
                assert np.sign(volume(atoms, center, neighbors)) == sign
                stereo_checks += 1
            coords = np.array([atoms[s] for s in serials])
            (score,) = [
                float(l.split()[3])
                for l in lines
                if l.startswith("REMARK VINA RESULT:")
            ]
            e = min(
                math.sqrt(
                    sum(math.dist(a, b) ** 2 for a, b in zip(coords, ref, strict=True))
                    / len(coords)
                )
                for ref in refs
            )
            contact = float(cdist(coords, contacts[dst]).min())
            metrics.append((e, contact))
            n_modes += 1
            rk = (task, arm, seed, len(metrics))
            actual = all_ranks[rk]
            assert rk not in seen_keys
            seen_keys.add(rk)
            assert abs(score - float(actual["score"])) < 1e-12
            err.append(abs(e - float(actual["rmsd_A"])))
            contacts_err.append(
                abs(contact - float(actual["nearest_receptor_heavy_A"]))
            )
        es = [m[0] for m in metrics]
        top, oracle = es[0], min(es)
        actual = all_cells[(task, arm, seed)]
        new = dict(
            engine=arm,
            cohort="cognate" if src == dst else "cross",
            modes=len(es),
            top1_A=top,
            oracle_A=oracle,
            regret_A=top - oracle,
            best3_A=min(es[:3]),
            best5_A=min(es[:5]),
            min_top1_contact_A=metrics[0][1],
            top1_hit=int(top <= 2),
            pool_hit=int(oracle <= 2),
            severe_top1=int(top > 5),
            hard_clash_top1=int(metrics[0][1] < 1),
        )
        for k, v in new.items():
            if k not in ("engine", "cohort"):
                assert abs(v - float(actual[k])) < TOL
        assert new["cohort"] == actual["task_type"] and actual["outcome"] == (
            "top1_hit" if top <= 2 else "ranking_miss" if oracle <= 2 else "pool_miss"
        )
        for k in ("cpu_s", "wall_s", "peak_rss_kib"):
            new[k] = receipt[k]
            assert abs(new[k] - float(actual[k])) < TOL
        for k, v in receipt["counters"].items():
            assert actual[k] == "" if v is None else float(actual[k]) == v
        new_cells.append(new)
    assert (
        len(seen_keys) == len(ranks) == n_modes
        and max(err) < TOL
        and max(contacts_err) < TOL
    )
    for s in summaries:
        group = [
            c
            for c in new_cells
            if c["engine"] == s["arm"] and s["cohort"] in ("all", c["cohort"])
        ]
        n = len(group)
        values = dict(
            planned=n,
            attempted=n,
            valid=n,
            hits=sum(c["top1_hit"] for c in group),
            severe=sum(c["severe_top1"] for c in group),
        )
        for k in ("top1_A", "best3_A", "best5_A", "oracle_A", "regret_A"):
            values[k] = statistics.mean(c[k] for c in group)
        es = sorted(c["top1_A"] for c in group)
        for q in (25, 50, 75, 90, 95):
            u = (n - 1) * q / 100
            a, b = math.floor(u), math.ceil(u)
            values[f"p{q}_A"] = es[a] + (u - a) * (es[b] - es[a])
        values.update(
            cpu_s=sum(x["cpu_s"] for x in group),
            wall_s=sum(x["wall_s"] for x in group),
            peak_rss_kib=max(x["peak_rss_kib"] for x in group),
        )
        assert all(abs(float(s[k]) - v) < TOL for k, v in values.items())
    assert {(s["arm"], s["cohort"]) for s in summaries} == set(
        itertools.product(ARMS, ("all", "cross", "cognate"))
    ) and len(summaries) == 15
    return dict(
        archive_sha256=sha(archive),
        archived_files=len(data),
        chemical_graphs=graphs,
        receptor_transforms=frames,
        complete_pools=len(cells),
        complete_modes=n_modes,
        pose_chirality_checks=stereo_checks,
        mapped_rank_errors_A=max(err),
        nearest_heavy_distance_error_A=max(contacts_err),
        summary_rows=len(summaries),
        comparison_tolerance=TOL,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mgam", type=Path)
    a = p.parse_args()
    print(json.dumps(check(a.mgam), indent=2))
