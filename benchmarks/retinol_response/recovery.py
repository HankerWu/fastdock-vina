"""Assemble the separately registered numerical recovery while retaining original failures."""

import argparse
from pathlib import Path

import numpy as np
from analyze import ARMS, read_csv, write_csv


def combine(primary, recovery, start_audit, out):
    bad = {
        r["id"]
        for r in read_csv(start_audit)
        if r["model"] == "wet"
        and r["CPU_finite"] == "0"
        and r["Reference_finite"] == "1"
    }
    out.mkdir(exist_ok=True, parents=True)
    for arm in ARMS:
        endpoints = {}
        for archive in sorted(recovery.glob(arm + "-*.npz")):
            rows = read_csv(archive.with_suffix(".csv"))
            coords = np.load(archive)
            for uid, pos, row in zip(
                coords["ids"], coords["coordinates"], rows, strict=True
            ):
                assert (
                    uid in bad
                    and uid not in endpoints
                    and row["platform"] == "Reference"
                )
                endpoints[uid] = (pos, row)
        assert set(endpoints) == (bad if arm in ("fixed", "responsive") else set())
        for archive in sorted(primary.glob(arm + "-*.npz")):
            rows = read_csv(archive.with_suffix(".csv"))
            block = np.load(archive)
            xyz = block["coordinates"]
            for i, row in enumerate(rows):
                row["platform"] = "CPU"
                if row["id"] in endpoints:
                    assert not np.isfinite(float(row["energy"]))
                    xyz[i], new_row = endpoints[row["id"]]
                    rows[i] = dict((k, new_row[k]) for k in row)
            np.savez_compressed(
                out / archive.name,
                ids=block["ids"],
                coordinates=xyz,
                mobile=block["mobile"],
            )
            write_csv(out / archive.with_suffix(".csv").name, rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("primary", "recovery", "start_audit", "out"):
        p.add_argument(k, type=Path)
    combine(**vars(p.parse_args()))
