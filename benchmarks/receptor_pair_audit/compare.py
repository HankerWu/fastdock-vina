"""Select frozen pairs from native receiver scores and tabulate crossover counterfactuals."""

import argparse
import collections
from pathlib import Path

from run import ARMS, TERMS, read, write


def summarize(directory):
    info = {}
    directions = collections.defaultdict(list)
    for row in read(directory / "inputs.csv"):
        g = row["query"], row["receiver"]
        if row["field"] == "receiver":
            info[*g, row["id"]] = row
            directions[g].append(row["id"])
    data = {}
    for row in read(directory / "scores.csv"):
        if row["status"] == "POSE":
            data[row["query"], row["receiver"], row["field"], row["arm"], row["id"]] = {
                k: float(row[k]) for k in TERMS
            }
    pairs, pools, crystal = [], [], []
    for g, ids in sorted(directions.items()):
        identity = dict(target=info[*g, ids[0]]["target"], query=g[0], receiver=g[1])
        blind = [i for i in ids if info[*g, i]["role"] == "blind"]
        (ref,) = set(ids) - set(blind)
        rec = [i for i in blind if (*g, "receiver", "native", i) in data]
        common = [i for i in rec if (*g, "cognate", "native", i) in data]

        def rmsd(uid):
            return float(info[*g, uid]["rmsd"])

        def best(values, field="receiver", arm="native", term="fixed"):
            return min(
                values, key=lambda i: (data[*g, field, arm, i][term], i), default=None
            )

        near = best([i for i in rec if rmsd(i) <= 2])
        for arm in ARMS:
            ref_c, ref_r = [data[*g, f, arm, ref] for f in ("cognate", "receiver")]
            crystal.append(
                dict(
                    **identity,
                    arm=arm,
                    id=ref,
                    **{k + "_cross_minus_cognate": ref_r[k] - ref_c[k] for k in TERMS},
                )
            )
            for field in ("receiver", "cognate"):
                for term in ("fixed", "self"):
                    winner = best(common, field, arm, term)
                    oracle = min(map(rmsd, common), default=None)
                    pools.append(
                        dict(
                            **identity,
                            field=field,
                            arm=arm,
                            reference=term,
                            blind=len(blind),
                            receiver_domain=len(rec),
                            both_domains=len(common),
                            winner=winner,
                            top_A=rmsd(winner) if winner else None,
                            oracle_A=oracle,
                            regret_A=rmsd(winner) - oracle if winner else None,
                        )
                    )
                for threshold in (2, 5):
                    other = best([i for i in rec if rmsd(i) > threshold])
                    pair = dict(
                        **identity,
                        field=field,
                        arm=arm,
                        threshold_A=threshold,
                        near=near,
                        near_A=rmsd(near) if near else None,
                        competitor=other,
                        competitor_A=rmsd(other) if other else None,
                    )
                    if not near or not other:
                        pair["status"] = "missing_class"
                    elif (*g, field, arm, near) not in data or (
                        *g,
                        field,
                        arm,
                        other,
                    ) not in data:
                        pair["status"] = "outside"
                    else:
                        pair["status"] = "ok"
                        for k in TERMS:
                            pair[k + "_near_minus_competitor"] = (
                                data[*g, field, arm, near][k]
                                - data[*g, field, arm, other][k]
                            )
                    pairs.append(pair)
    return {"pairs.csv": pairs, "pools.csv": pools, "crystal.csv": crystal}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    a = p.parse_args()
    for file, rows in summarize(a.directory).items():
        write(a.directory / file, rows)
