"""Fixed-topology native Vina on frozen MGAM pools and labeled reference controls."""

import argparse
import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
from rdkit import Chem

HERE = Path(__file__).resolve().parent
BENCH = HERE.parents[2]
sys.path.insert(0, str(BENCH / "score_transfer_audit"))
from common import atom_lines, blocks, coordinate_id, write


def digest(data):
    return hashlib.sha256(data).hexdigest()


def positions(text):
    return {
        int(l[6:11]): np.array([float(l[i : i + 8]) for i in (30, 38, 46)])
        for l in atom_lines(text)
    }


def freeze_template(text):
    return tuple(
        l[:30] + l[54:] if l.startswith(("ATOM", "HETATM")) else l
        for l in text.splitlines()
        if not l.startswith("REMARK")
    )


def error(text, ref):
    xyz = positions(text)
    x = np.array([xyz[i] for i in ref["serials"]])
    return float(
        np.sqrt(
            np.sum((x - np.array(ref["references"])) ** 2, axis=2).mean(axis=1).min()
        )
    )


def reference_input(template, ref, bondfile):
    data = positions(template)
    heavy = dict(zip(ref["serials"], np.array(ref["references"])[0], strict=True))
    labels = next(
        l.split()[2] for l in template.splitlines() if l.startswith("REMARK SMILES ")
    )
    mol = Chem.MolFromSmiles(labels)

    def mapping(prefix):
        pairs = {}
        for l in template.splitlines():
            if l.startswith(prefix):
                t = list(map(int, l[len(prefix) :].split()))
                pairs.update(dict(zip(t[::2], t[1::2], strict=True)))
        return pairs

    idx = mapping("REMARK SMILES IDX ")
    assert set(idx.values()) == set(heavy) and set(idx) == set(
        range(1, mol.GetNumAtoms() + 1)
    )
    edges = {
        tuple(sorted((idx[b.GetBeginAtomIdx() + 1], idx[b.GetEndAtomIdx() + 1])))
        for b in mol.GetBonds()
    }
    hp = mapping("REMARK H PARENT ")
    parents = {hyd: idx[parent] for parent, hyd in hp.items()}
    assert set(parents) == data.keys() - heavy.keys()
    edges.update(tuple(sorted((h, v))) for h, v in parents.items())
    for h, parent in parents.items():
        vec = data[h] - data[parent]
        assert 0.6 < np.linalg.norm(vec) < 1.35
        heavy[h] = heavy[parent] + vec
    bondfile.write_text("".join(f"{x} {y}\n" for x, y in sorted(edges)))
    lines = []
    for l in template.splitlines():
        if l.startswith(("ATOM", "HETATM")):
            co = heavy[int(l[6:11])]
            l = l[:30] + "".join(f"{v:8.3f}" for v in co) + l[54:]
        lines.append(l)
    return "\n".join(lines) + "\n"


def execute(cmd, log):
    start = time.perf_counter()
    with log.open("w") as f:
        proc = subprocess.Popen(list(map(str, cmd)), stdout=f, stderr=subprocess.STDOUT)
        _, status, usage = os.wait4(proc.pid, 0)
        proc.returncode = os.waitstatus_to_exitcode(status)
    receipt = dict(
        cmd=list(map(str, cmd)),
        exit=proc.returncode,
        cpu_s=usage.ru_utime + usage.ru_stime,
        wall_s=time.perf_counter() - start,
        peak_rss_KiB=usage.ru_maxrss,
        log_sha256=digest(log.read_bytes()),
    )
    log.with_suffix(".json").write_text(json.dumps(receipt, indent=2) + "\n")
    return proc.returncode


def run(a):
    a.out.mkdir(exist_ok=True, parents=True)
    frozen = json.loads((a.experiment / "freeze.json").read_text())
    assert (
        digest(a.stable.read_bytes())
        == "7e4628dbde385430af9ba56dd80c9c3384fa75744018517c350cc10f0f985615"
    )
    scores = []
    members = []
    checks = []
    topos = []
    for task in frozen["tasks"]:
        case = task["task_id"]
        work = a.out / "raw" / case
        work.mkdir(exist_ok=True, parents=True)
        data = a.experiment / "inputs"
        for k in ("receptor", "ligand", "reference"):
            assert (
                digest((data / task[k]).read_bytes())
                == frozen["sha256"]["inputs/" + task[k]]
            )
        ligand = data / task["ligand"]
        receptor = data / task["receptor"]
        template = ligand.read_text()
        ref = json.loads((data / task["reference"]).read_text())
        bond = work / "bonds.txt"
        reference = work / "reference.pdbqt"
        reference.write_text(reference_input(template, ref, bond))
        assert error(reference.read_text(), ref) < 0.001
        ids = {}
        roles = {}
        for p in sorted((a.experiment / "raw").glob(f"nominal.{case}.*.json")):
            receipt = json.loads(p.read_text())
            blob = p.with_suffix(".pdbqt").read_bytes()
            assert digest(blob) == receipt["pose_sha256"]
            for rank, model in enumerate(blocks(blob.decode()), 1):
                assert freeze_template(model) == freeze_template(template)
                key = coordinate_id(model)
                ids[key] = model
                roles[key] = "blind"
                members.append(
                    dict(
                        task=case,
                        arm=receipt["arm"],
                        seed=receipt["seed"],
                        native_rank=rank,
                        id=key,
                        rmsd_A=error(model, ref),
                    )
                )
        original = coordinate_id(reference.read_text())
        assert original not in ids
        ids[original] = reference.read_text()
        roles[original] = "reference"
        original_edges = set(
            tuple(sorted(map(int, l.split()))) for l in bond.read_text().splitlines()
        )
        hashes = {}
        for tag, params in (
            ("prepared", [ligand]),
            ("explicit", [ligand, bond]),
            ("ref_explicit", [reference, bond]),
        ):
            log = work / (tag + ".log")
            assert execute([a.probes / "topology", *params], log) == 0
            hashes[tag] = digest(log.read_bytes())
            actual = {
                tuple(map(int, l.split()[1:3]))
                for l in log.read_text().splitlines()
                if l.startswith("bond ")
            }
            if tag != "prepared":
                assert actual == original_edges
        topos.append(dict(task=case, **hashes))
        assert len(set(hashes.values())) == 1, (
            "Prepared graph differs from complete chemistry. Explicit alternate engine required."
        )
        box = [str(task[f"{k}_{v}"]) for k in ("center", "size") for v in "xyz"]
        flags = [
            w
            for k in ("center", "size")
            for v in "xyz"
            for w in ("--" + k + "_" + v, str(task[k + "_" + v]))
        ]
        local = work / "local.pdbqt"
        localok = (
            execute(
                [
                    a.stable,
                    "--ligand",
                    reference,
                    "--ligand_bonds",
                    bond,
                    "--receptor",
                    receptor,
                    "--local_only",
                    "--seed",
                    "410017",
                    "--cpu",
                    "1",
                    *flags,
                    "--out",
                    local,
                ],
                work / "local.log",
            )
            == 0
        )
        if localok:
            relaxed = local.read_text()
            assert freeze_template(relaxed) == freeze_template(template)
            rk = coordinate_id(relaxed)
            assert rk not in ids
            ids[rk] = relaxed
            roles[rk] = "local_reference"
        files = []
        for key, txt in sorted(ids.items()):
            path = work / (key + ".pdbqt")
            path.write_text(txt)
            files.append(path)
        log = work / "score.log"
        assert (
            execute([a.probes / "score", "vina", receptor, ligand, *box, *files], log)
            == 0
        )
        vals = {}
        for l in log.read_text().splitlines():
            if not l.startswith(("POSE ", "FAILED ")):
                continue
            tag, idx, tail = l.split(maxsplit=2)
            key = files[int(idx)].stem
            item = dict(
                task=case,
                id=key,
                role=roles[key],
                rmsd_A=error(ids[key], ref),
                status=tag,
            )
            if tag == "POSE":
                fs, self_e, inter, intra = map(float, tail.split())
                item.update(fixed=fs, self_e=self_e, inter=inter, intra=intra)
                vals[key] = fs
            scores.append(item)
        assert len([r for r in scores if r["task"] == case]) == len(files)
        best = min((u for u in vals if roles[u] == "blind"), key=lambda u: (vals[u], u))
        expected = [original, best] + ([rk] if localok else [])
        for n, key in enumerate(expected):
            log = work / f"cli{n}.log"
            assert (
                execute(
                    [
                        a.stable,
                        "--receptor",
                        receptor,
                        "--ligand",
                        ligand,
                        "--pose_coordinates",
                        work / (key + ".pdbqt"),
                        "--unbound_energy",
                        "0",
                        "--score_only",
                        "--seed",
                        "410017",
                        "--cpu",
                        "1",
                        *flags,
                    ],
                    log,
                )
                == 0
            )
            cli = float(
                next(
                    l.rsplit(":", 1)[1].split()[0]
                    for l in log.read_text().splitlines()
                    if l.startswith("Estimated Free Energy")
                )
            )
            assert abs(cli - vals[key]) <= 0.00051
            checks.append(
                dict(task=case, id=key, role=roles[key], cli=cli, probe=vals[key])
            )
    write(a.out / "scores.csv", scores)
    write(a.out / "members.csv", members)
    write(a.out / "topology.csv", topos)
    write(a.out / "cli.csv", checks)
    print(len(members), len(scores), len(checks), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for param in ("experiment", "out", "probes", "stable"):
        p.add_argument("--" + param, type=Path, required=True)
    a = p.parse_args()
    for k in vars(a):
        setattr(a, k, getattr(a, k).resolve())
    run(a)
