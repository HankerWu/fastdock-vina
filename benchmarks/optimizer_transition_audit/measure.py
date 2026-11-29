"""Receptor-frame coordinate and native search-count checks shared by the retrospective audits."""

import csv
import hashlib
import re

import numpy as np


def sha(data):
    return hashlib.sha256(data).hexdigest()


def reference(query, receiver):
    keys = sorted(query["ca"].keys() & receiver["ca"].keys())
    keys = [
        k
        for k in keys
        if all(
            np.linalg.norm(np.array(m["ca"][k]) - m["center"]) < 14
            for m in (query, receiver)
        )
    ]
    assert len(keys) >= 12
    a, b = [np.array([m["ca"][k] for k in keys]) for m in (query, receiver)]
    u, _, vt = np.linalg.svd((a - a.mean(0)).T @ (b - b.mean(0)))
    sign = np.diag([1, 1, np.linalg.det(u @ vt)])
    return (np.array(query["mapped"]) - a.mean(0)) @ (u @ sign @ vt) + b.mean(0)


def errors(text, serials, ref):
    result = []
    for model in text.split("ENDMDL")[:-1]:
        coords = {
            int(l[6:11]): [float(l[i : i + 8]) for i in (30, 38, 46)]
            for l in model.splitlines()
            if l.startswith(("ATOM", "HETATM"))
        }
        xyz = np.array([coords[i] for i in serials])
        diff = xyz - ref
        result.append(
            float(np.sqrt(np.einsum("sij,sij->s", diff, diff) / len(serials)).min())
        )
    return result


def check_cost_counts(log, row):
    workers = [
        dict(re.findall(r"([a-z_]+)=(\d+)", line))
        for line in log.splitlines()
        if line.startswith("Search trajectory:")
    ]
    assert len(workers) == 3 and [w["index"] for w in workers] == ["1", "2", "3"]
    for name in ("hunt_evals", "second_evals"):
        assert sum(int(w[name]) for w in workers) == int(row[name])
    explicit = next(l for l in log.splitlines() if l.startswith("Search counters:"))
    assert re.search(r"\bexplicit_evals=(\d+)", explicit)[1] == row["explicit_evals"]
    return [int(w["hunt_calls"]) for w in workers]


def write_csv(rows):
    import io

    out = io.StringIO()
    writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return out.getvalue()
