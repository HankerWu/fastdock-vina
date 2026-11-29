"""Audit direct donor slots against the archived native hunts; optionally collect a new replay."""

import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
import tarfile
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
SCOUT = HERE.parent / "scout"
sys.path.insert(0, str(HERE.parents[1] / "exploration_allocation"))
from analyze_trace import rows, save, workers

CATEGORIES = ("initial", "local", "base", "left", "right", "absent")
STAGES = ("hunt_evals", "second_evals", "explicit_evals")
FIELDS = ("all", "accepted", "sent", "near", "near_accepted", "near_sent")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def fixtures():
    for part in ("initial", "extended"):
        folder = SCOUT / ("trace-" + part)
        for row in rows(folder / "manifest.csv"):
            yield part, folder, row


def probe_lines(log):
    raw = b"".join(re.findall(rb"DONOR (?:worker|[0-7] [0-7] [0-7] [0-7])\n", log))
    assert raw.count(b"DONOR ") == log.count(b"DONOR ")
    return raw


def native_counts(log):
    pairs = re.findall(
        rb"Search trajectory: .*?hunt_evals=(\d+).*?second_evals=(\d+)", log
    )
    (explicit,) = re.findall(rb"Search counters: [^\n]*?explicit_evals=(\d+)", log)
    assert len(pairs) == 3
    return (sum(int(a) for a, b in pairs), sum(int(b) for a, b in pairs), int(explicit))


def collect(replay, out):
    """Keep compressed raw diagnostic logs; the coordinates already live in scout/."""
    out.mkdir(parents=True, exist_ok=True)
    src = SCOUT / "KEAP1"
    native = {row["key"]: row for row in rows(src / "cells.csv")}
    records = []
    with tarfile.open(src / "raw.tar.xz") as archive:
        for part, folder, ref in fixtures():
            result = replay / part
            (row,) = (
                r for r in rows(result / "manifest.csv") if r["key"] == ref["key"]
            )
            name = row["name"]
            assert row["status"] == "ok"
            for f in (*STAGES, "pool_sha256"):
                assert row[f] == ref[f] == native[row["key"]][f]
            pool = (result / (name + ".pdbqt")).read_bytes()
            assert pool == archive.extractfile(row["key"] + ".pdbqt").read()
            assert sha(pool) == row["pool_sha256"]
            trace = gzip.decompress((result / (name + ".txt.gz")).read_bytes())
            assert trace == gzip.decompress((folder / (name + ".txt.gz")).read_bytes())
            log = (result / (name + ".log")).read_bytes()
            # Native progress asterisks may precede a line on single-CPU stdout/stderr.
            raw = probe_lines(log)
            original_log = archive.extractfile(row["key"] + ".log").read()
            assert (
                native_counts(log)
                == native_counts(original_log)
                == tuple(int(ref[f]) for f in STAGES)
            )
            (out / (name + ".gz")).write_bytes(gzip.compress(log, mtime=0))
            records.append(
                dict(
                    key=row["key"],
                    raw_sha256=sha(raw),
                    log_sha256=sha(log),
                    trace_sha256=sha(trace),
                    pool_sha256=sha(pool),
                    **{f: row[f] for f in STAGES},
                )
            )
    save(out / "replay.csv", records)


def first_hit(hits):
    if hits:
        return hits[0]
    return ("", "none")


def summarize(raw_folder, out):
    counts = Counter()
    worker_rows = []
    category_rows = []
    hits = []
    certificates = {r["key"]: r for r in rows(raw_folder / "replay.csv")}
    for part, folder, ref in fixtures():
        key, name = ref["key"], ref["name"]
        trace = folder / (name + ".txt.gz")
        log = gzip.decompress((raw_folder / (name + ".gz")).read_bytes())
        raw = probe_lines(log)
        cert = certificates[key]
        assert sha(log) == cert["log_sha256"] and native_counts(log) == tuple(
            int(ref[f]) for f in STAGES
        )
        assert (
            sha(raw) == cert["raw_sha256"]
            and sha(gzip.decompress(trace.read_bytes())) == cert["trace_sha256"]
        )
        assert all(cert[f] == ref[f] for f in ("pool_sha256", *STAGES))
        blocks = raw.decode().split("DONOR worker\n")
        assert len(blocks) == 4 and blocks[0] == ""
        query = json.loads((folder / (name + ".references.json")).read_text())
        references = np.array(query["mappings"])
        for worker, ((serial, steps), block) in enumerate(
            zip(workers(trace), blocks[1:], strict=True), 1
        ):
            donors = iter(block.splitlines())
            positions = [serial.index(i) for i in query["serial"]]
            local_counts = Counter()
            worker_hits = []
            de_hits = []
            identity = dict(
                query=ref["query"],
                receiver=ref["receiver"],
                seed=ref["seed"],
                worker=worker,
            )
            for i, event in enumerate(steps):
                assert i == event["step"]
                if i < 8:
                    category = "initial"
                elif i % 8 == 0:
                    category = "local"
                else:
                    lead, target, base, left, right = next(donors).split()
                    triple = [int(base), int(left), int(right)]
                    assert (
                        lead == "DONOR"
                        and int(target) == i % 8
                        and len(set(triple + [int(target)])) == 4
                    )
                    assert set(triple) <= set(range(8))
                    category = (
                        ("base", "left", "right")[triple.index(0)]
                        if 0 in triple
                        else "absent"
                    )
                distance = np.sqrt(
                    np.mean(
                        np.sum((event["xyz"][positions] - references) ** 2, axis=-1),
                        axis=-1,
                    )
                ).min()
                near = distance <= 2.0
                accepted, sent = event["accepted"], event["saved"]
                indicators = (1, accepted, sent, near, near and accepted, near and sent)
                for field, value in zip(FIELDS, indicators, strict=True):
                    local_counts[category, field] += int(value)
                if near:
                    worker_hits.append((i, category))
                    if category not in ("initial", "local"):
                        de_hits.append((i, category))
                    hits.append(
                        dict(
                            **identity,
                            step=i,
                            category=category,
                            rmsd_A=distance,
                            accepted=int(accepted),
                            sent=int(sent),
                        )
                    )
            assert next(donors, None) is None
            counts.update(local_counts)
            first, method = first_hit(worker_hits)
            first_de, de_method = first_hit(de_hits)
            worker_rows.append(
                dict(
                    **identity,
                    hunts=len(steps),
                    near=len(worker_hits),
                    near_de=len(de_hits),
                    first_step=first,
                    first_kind=method,
                    first_de_step=first_de,
                    first_de_kind=de_method,
                )
            )
            for category in CATEGORIES:
                category_rows.append(
                    dict(
                        **identity,
                        category=category,
                        **{f: local_counts[category, f] for f in FIELDS},
                    )
                )
    assert len(worker_rows) == 24
    save(out / "workers.csv", worker_rows)
    save(out / "worker_categories.csv", category_rows)
    save(out / "near_hunts.csv", hits)
    save(
        out / "counts.csv",
        [dict(category=c, **{f: counts[c, f] for f in FIELDS}) for c in CATEGORIES],
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--collect", type=Path, metavar="REPLAY")
    p.add_argument(
        "--output", type=Path, help="write a new archive and analysis to this directory"
    )
    args = p.parse_args()
    if args.collect and not args.output:
        p.error("--collect requires --output")
    with TemporaryDirectory() as d:
        out = args.output or Path(d)
        out.mkdir(parents=True, exist_ok=True)
        raw_folder = HERE / "raw"
        if args.collect:
            raw_folder = out / "raw"
            collect(args.collect, raw_folder)
        summarize(raw_folder, out)
        if not args.output:
            for fn in (
                "workers.csv",
                "worker_categories.csv",
                "near_hunts.csv",
                "counts.csv",
            ):
                assert (out / fn).read_bytes() == (HERE / fn).read_bytes(), fn
            print(
                "Verified all eight native trace identities, 24 worker joins, and direct donor census."
            )
