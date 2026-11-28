"""Independently compare the release replay with actual coordinates and assay labels."""
import argparse
import csv
import hashlib
import itertools
import json
import statistics
import tarfile
from collections import defaultdict
from pathlib import Path

from scipy.stats import kendalltau, spearmanr

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / "fork_round/affinity"
RELEASE = "7e4628dbde385430af9ba56dd80c9c3384fa75744018517c350cc10f0f985615"


def table(name):
    with (PREVIOUS / name).open() as stream:
        return list(csv.DictReader(stream))


def score():
    scores, strata = defaultdict(list), defaultdict(list)
    cpu = wall = 0.0
    peak = modes = 0
    counts = dict.fromkeys(("hunt_evals", "second_evals", "explicit_evals"), 0)
    with tarfile.open(HERE / "affinity/repeat.tar.xz") as archive, tarfile.open(PREVIOUS / "raw_candidate.tar.xz") as history:
        inputs = json.load(archive.extractfile("inputs.json"))
        assert inputs["files"] == json.loads((PREVIOUS / "inputs.json").read_text())["files"]
        names = {m for m in history.getnames() if m.startswith("outputs/candidate/nominal/") and m.endswith(".json")}
        assert names == {m for m in archive.getnames() if m.startswith("outputs/candidate/nominal/") and m.endswith(".json")}
        assert len(names) == 140
        for name in sorted(names):
            data, old = [json.load(z.extractfile(name)) for z in (archive, history)]
            assert data["binary_sha256"] == old["binary_sha256"] == RELEASE
            for f in ("receptor", "assay", "compound", "seed", "cap", "valid", "exit_status", "top_score", "modes", "output_sha256", *counts, "late_prescore"):
                assert data[f] == old[f], (name, f)
            assert data["valid"] and data["exit_status"] == 0 and data["command"][1:] == old["command"][1:]
            posefile = name[:-5] + ".pdbqt"
            body = archive.extractfile(posefile).read()
            assert body == history.extractfile(posefile).read()
            assert hashlib.sha256(body).hexdigest() == data["output_sha256"]
            values = [float(l.split()[3]) for l in body.splitlines() if l.startswith(b"REMARK VINA RESULT:")]
            assert values[0] == data["top_score"] and len(values) == data["modes"]
            modes += len(values)
            scores[data["assay"], data["receptor"], data["compound"]].append(values[0])
            for field in counts:
                counts[field] += data[field]
            cpu += data["user_s"] + data["sys_s"]
            wall += data["wall_s"]
            peak = max(peak, data["maxrss_kib"])
    for r in table("ligands.csv"):
        if (r["stage"], r["engine"]) == ("nominal", "candidate"):
            values = scores.pop((r["assay"], r["receptor"], r["compound"]))
            assert len(values) == 2
            s = statistics.median(values)
            assert abs(s - float(r["score"])) < 1e-9
            strata[r["target"], r["assay"], r["receptor"]].append((float(r["value_nM"]), s, r["compound"]))
    assert not scores
    raw_pairs = {(r["assay"],r["receptor"],r["stronger"],r["weaker"]):r for r in table("pairs.csv")
                 if r["stage"] == "nominal" and r["engine"] == "candidate" and float(r["fold"]) >= 3}
    details = []
    for (target, assay, receptor), compounds in sorted(strata.items()):
        correct = eligible = 0
        for stronger, weaker in itertools.combinations(sorted(compounds), 2):
            if weaker[0] / stronger[0] < 3:
                continue
            gap = weaker[1] - stronger[1]
            credit = 0.5 if gap == 0 else int(gap > 0)
            old = raw_pairs.pop((assay, receptor, stronger[2], weaker[2]))
            assert abs(gap - float(old["weaker_minus_stronger"])) < 1e-9 and credit == float(old["credit"])
            eligible += 1
            correct += credit
        x, y, _ = zip(*compounds)
        rho, tau = spearmanr(x,y).statistic, kendalltau(x,y).statistic
        details.append(dict(target=target, assay=assay, receptor=receptor, ligands=len(compounds),
                            rho=rho, tau_b=tau, correct=correct, pairs=eligible))
    assert not raw_pairs and sum(r["pairs"] for r in details) == 187
    return dict(identical_pools=len(names), published_modes=modes, binary_sha256=RELEASE, cpu_s=cpu,
                job_wall_s=wall, peak_rss_kib=peak, **counts, assays=details)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    actual = score()
    path = HERE / "affinity/repeat.json"
    if parser.parse_args().write:
        path.write_text(json.dumps(actual, indent=2) + "\n")
    else:
        assert actual == json.loads(path.read_text())
    print(actual["identical_pools"], "identical pools;", sum(r["correct"] for r in actual["assays"]), "/ 187")
