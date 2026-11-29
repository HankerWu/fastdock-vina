"""Seven native programs, independently calibrated on discovery then confirmed without refitting."""
import argparse
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
sys.path.insert(0, str(BENCH / "round_evaluation"))
import resource_match as timing
import upstream_counts

timing.ROLES = ("official", "parent", "stable", "differential", "blind", "detached", "candidate")
timing.timing.ARMS = timing.ROLES
timing.panel.engine.PRO_COUNTERS += ("detached",)
timing.DISCOVERY = 293401
timing.SEEDS = (293409, 293419)
timing.OUT = HERE / "cost"
upstream_counts.cost_counts.OUT = timing.OUT
original_decisions = timing.decisions


def decisions(rows, frozen):
    result = original_decisions(rows, frozen)
    for seeds in result.values():
        for d in seeds.values():
            d["all_seven_cpu"] = d.pop("all_six_cpu")
            d["scout_clock_cpu"] = d.pop("adaptive_blind_cpu")
            d["scout_clock_cpu_eg"] = d.pop("adaptive_blind_cpu_eg")
            d["scout_clock_eg_ratio"] = d.pop("adaptive_blind_eg_ratio")
            pair = ("detached", "candidate")
            matched = timing.matched(pair, d["candidate_to_comparator"], d["target_ratios"], d["repeat_ratios"])
            counts = d["total_eg"]
            ratio = counts["candidate"] / counts["detached"] if all(k in counts for k in pair) else None
            d.update(scout_detached_cpu=matched, scout_detached_eg_ratio=ratio,
                     scout_detached_cpu_eg=bool(matched and ratio is not None and 0.8 <= ratio <= 1.25))
    return result


if __name__ == "__main__":
    timing.decisions = decisions
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=("run", "observers", "verify"))
    p.add_argument("paths", nargs="*", type=lambda p: Path(p).resolve())
    a = p.parse_args()
    if a.action == "run":
        work, *paths = a.paths
        timing.run(work, dict(zip(timing.ROLES, paths, strict=True)))
    elif a.action == "observers":
        upstream_counts.cost_counts.collect(*a.paths)
    else:
        timing.verify()
        upstream_counts.cost_counts.check()
