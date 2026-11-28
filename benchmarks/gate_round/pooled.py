"""Combine the archived eight-target panel and HSP90AA1 on four immutable reciprocal cells per target."""
import argparse
from collections import Counter
from pathlib import Path
import statistics
import sys
import tempfile

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
sys.path.insert(0, str(BENCH / "geometry_comparison/upstream/four_versions"))
import evaluate

SOURCES = (BENCH / "fork_structure/disclosed/pooled_reciprocal", HERE / "holdout/results")


def collect(out):
    rows, origins = [], []
    for source in SOURCES:
        table = source / "cells.csv"
        add = [r for r in evaluate.read(table) if r["cohort"] == "reciprocal"]
        origins.extend(dict(key=r["key"], table=str(table.relative_to(BENCH))) for r in add)
        rows.extend(add)
    assert len({r["key"] for r in rows}) == len(rows) == 144
    ref = None
    for arm in evaluate.ARMS:
        cells = [r for r in rows if r["arm"] == arm]
        counts = Counter(r["target"] for r in cells)
        assert len(counts) == 9 and set(counts.values()) == {4}
        assert {r["seed"] for r in cells} == {"85231", "85237"}
        identities = {tuple(r[k] for k in ("target", "query", "receiver", "seed")) for r in cells}
        assert len(identities) == 36 and (ref is None or identities == ref)
        ref = identities
    out.mkdir(parents=True, exist_ok=True)
    evaluate.csvfile(out / "cells.csv", sorted(rows, key=lambda r: r["key"]))
    evaluate.csvfile(out / "source_index.csv", sorted(origins, key=lambda r: r["key"]))
    evaluate.summaries(out)
    # Preserve the standard summaries and attach magnitudes to each signed contrast.
    paired = evaluate.read(out / "paired.csv")
    metrics = ("first", "best5", "best", "regret")
    assert all(r["baseline_status"] == r["candidate_status"] == "ok" for r in paired)
    for row in paired:
        for metric in metrics:
            delta = float(row["delta_" + metric])
            row["abs_delta_" + metric] = abs(delta)
            row["direction_" + metric] = ("improved" if delta < -1e-8 else
                                          "worse" if delta > 1e-8 else "tied")
    evaluate.csvfile(out / "paired.csv", paired)
    magnitudes = []
    for summary in evaluate.read(out / "paired_summary.csv"):
        subset = [r for r in paired if r["baseline"] == summary["baseline"] and
                  (summary["target"] == "ALL" or r["target"] == summary["target"])]
        for metric in metrics:
            counts = Counter(r["direction_" + metric] for r in subset)
            signed = [float(r["delta_" + metric]) for r in subset]
            absolute = [r["abs_delta_" + metric] for r in subset]
            magnitudes.append(dict(baseline=summary["baseline"], target=summary["target"],
                                   metric=metric, n=len(subset), improved=counts["improved"],
                                   tied=counts["tied"], worse=counts["worse"],
                                   mean_delta_A=statistics.mean(signed), median_delta_A=statistics.median(signed),
                                   mean_abs_delta_A=statistics.mean(absolute),
                                   median_abs_delta_A=statistics.median(absolute)))
    evaluate.csvfile(out / "changes.csv", magnitudes)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    output = HERE / "pooled"
    if args.write:
        collect(output)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            new = Path(tmp)
            collect(new)
            for name in ("cells", "source_index", "summary", "paired", "paired_summary", "changes"):
                assert (new / f"{name}.csv").read_bytes() == (output / f"{name}.csv").read_bytes(), name
        print("Verified 36 reciprocal cells per source and all nine target strata.")
