"""Summarize confirmed compute and endpoint differences one direction/stream at a time."""
import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
STAGES = ("hunt_evals", "second_evals", "explicit_evals")


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def rows():
    root = HERE / "cost"
    c = json.loads((root / "confirmation.json").read_text())
    raw = [r for r in read(root / "cells.csv") if r["cohort"].startswith("budget0-")]
    passive = {r["key"]: r for r in read(root / "upstream_counts.csv")}
    output = []
    for d, streams in c.items():
        for seed, decision in streams.items():
            records = {r["arm"]: r for r in raw if r["seed"] == seed and f"{r['query']}-{r['receiver']}" == d}
            for other, control in records.items():
                if other == "candidate":
                    continue
                scout = records["candidate"]
                counter = passive.get(control["key"], control)
                eg = sum(int(scout[k]) for k in STAGES) / sum(int(counter[k]) for k in STAGES)
                cpu = decision["candidate_to_comparator"][other]
                ok = (0.8 <= cpu <= 1.25 and all(0.8 <= decision["target_ratios"][a] <= 1.25
                      and decision["repeat_ratios"][a] <= 1.25 for a in ("candidate", other)))
                both = ok and 0.8 <= eg <= 1.25
                primary = other in ("blind", "detached")
                if primary:
                    key = "clock" if other == "blind" else "detached"
                    assert both == decision[f"scout_{key}_cpu_eg"]
                output.append(dict(direction=d, seed=seed, comparator=other, preregistered_pair=int(primary),
                    seven_cpu=int(decision["all_seven_cpu"]), cpu_ratio=cpu, eg_ratio=eg,
                    confirmed_cpu=int(ok), confirmed_cpu_eg=int(both),
                    scout_top1=scout["first"], control_top1=control["first"],
                    scout_oracle=scout["best"], control_oracle=control["best"],
                    top1_difference=float(scout["first"])-float(control["first"]),
                    oracle_difference=float(scout["best"])-float(control["best"])))
    return output


if __name__ == "__main__":
    import argparse, io
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    table = rows()
    f = io.StringIO()
    writer = csv.DictWriter(f, table[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(table)
    target = HERE / "cost/paired.csv"
    if a.write:
        target.write_text(f.getvalue())
    else:
        assert target.read_text() == f.getvalue()
