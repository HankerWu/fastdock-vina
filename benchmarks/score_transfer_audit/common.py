"""Original-graph two-potential scoring, with auditable coordinate identities and receipts."""

import csv
import hashlib
import json
import math
import os
import resource
import subprocess
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
ROOT = BENCH.parent
SCORERS = ("vina", "vinardo")


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def write(path, rows):
    fields = dict.fromkeys(k for row in rows for k in row)
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def save(path, obj):
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n")


def atom_lines(model):
    return [
        line for line in model.splitlines() if line.startswith(("ATOM  ", "HETATM"))
    ]


def coordinate_id(model):
    # Preserve prepared PDBQT atom order and atom serial/coordinate decimal representation.
    atoms = atom_lines(model)
    return digest("\n".join(line[6:11] + line[30:54] for line in atoms).encode())


def blocks(pool):
    assert pool.startswith("MODEL 1\n") and pool.endswith("ENDMDL\n")
    for expected, item in enumerate(pool.split("ENDMDL\n")[:-1], 1):
        header, model = item.split("\n", 1)
        assert int(header.split()[1]) == expected
        yield model


def model_score(block):
    return float(
        next(
            l.split()[3]
            for l in block.splitlines()
            if l.startswith("REMARK VINA RESULT:")
        )
    )


def rescore(work, probe, key, receptor, ligand, center, size, models):
    work.mkdir(parents=True)
    ids = sorted(models)
    files = {}
    for uid in ids:
        p = work / (uid + ".pdbqt")
        p.write_text(models[uid])
        files[uid] = str(p)
    input_identity = dict(
        receptor_sha256=digest(receptor.read_bytes()),
        ligand_sha256=digest(ligand.read_bytes()),
    )
    # The frozen ligands use ordinary XS heavy atoms and polar hydrogens. Their
    # scored atoms are exactly the former. Check validity from the text geometry.
    radii = [math.ceil(span / 0.375) * 0.375 / 2 for span in size]
    result = {}
    for uid in ids:
        atoms = atom_lines(models[uid])
        heavy = [l for l in atoms if l.split()[-1] not in ("H", "HD")]
        assert all(
            l.split()[-1]
            in ("C", "A", "N", "NA", "O", "OA", "S", "SA", "P", "F", "Cl", "Br", "I")
            for l in heavy
        )
        excess = max(
            abs(float(l[i : i + 8]) - center[axis]) - radii[axis]
            for l in heavy
            for axis, i in enumerate((30, 38, 46))
        )
        result[uid] = {"id": uid, "max_axis_excess_A": excess}
    receipts = []
    for scorer in SCORERS:
        ids_run = ids if scorer == "vina" else ids[::-1]
        cmd = [
            str(probe),
            scorer,
            str(receptor),
            str(ligand),
            *map(str, center),
            *map(str, size),
            *(files[uid] for uid in ids_run),
        ]
        log = work / (scorer + ".log")
        before = time.perf_counter()
        with log.open("w") as f:
            proc = subprocess.Popen(cmd, stdout=f, stderr=subprocess.STDOUT)
            _, status, usage = os.wait4(proc.pid, 0)
            proc.returncode = os.waitstatus_to_exitcode(status)
        if proc.returncode:
            raise RuntimeError(log.read_text()[-1200:])
        receipt = dict(
            key=key,
            scorer=scorer,
            cpu_s=usage.ru_utime + usage.ru_stime,
            wall_s=time.perf_counter() - before,
            peak_rss_kib=usage.ru_maxrss,
            stdout_sha256=digest(log.read_bytes()),
            probe_sha256=digest(probe.read_bytes()),
            center=center,
            size=size,
            input_order=ids_run,
            **input_identity,
        )
        receipts.append(receipt)
        seen = set()
        for line in log.read_text().splitlines():
            if not line.startswith(("POSE ", "FAILED ")):
                continue
            status, index, *extra = line.split(maxsplit=2)
            uid = ids_run[int(index)]
            assert uid not in seen
            seen.add(uid)
            assert (status == "POSE") == (result[uid]["max_axis_excess_A"] <= 0.0001)
            result[uid][scorer + "_status"] = status
            if status == "POSE":
                for term, val in zip(
                    ("fixed", "self", "inter", "intra"),
                    map(float, extra[0].split()),
                    strict=True,
                ):
                    result[uid][scorer + "_" + term] = val
        assert seen == set(ids)
    return result, receipts


def timed(run, work, out):
    before = time.perf_counter()
    start = time.process_time()
    work.mkdir(parents=True, exist_ok=False)
    out.mkdir(parents=True, exist_ok=True)
    receipts = run()
    save(
        out / "receipts.json",
        dict(
            launches=receipts,
            analysis_cpu_s=time.process_time() - start,
            elapsed_s=time.perf_counter() - before,
            analysis_peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        ),
    )
