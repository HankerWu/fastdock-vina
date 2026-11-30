"""Read native NetCDFs and test state coverage and completeness without releasing an affinity."""
from pathlib import Path
import argparse
import json
from math import isclose
import tempfile
from native_archive import unpack
import netCDF4
import numpy as np
import zstandard


def leg_evidence(root, leg):
    base = root / leg
    receipt = json.loads((base / "process.json").read_text())
    fn, = base.glob("work/*/simulation.nc")
    chk, = base.glob("work/*/checkpoint.chk")
    with netCDF4.Dataset(fn) as data, netCDF4.Dataset(chk) as checkpoint:
        u = data["energies"][:]
        states = data["states"][:]
        frames, replicas, windows = u.shape
        if np.ma.getmaskarray(u).any() or not np.isfinite(u.data).all():
            raise ValueError(f"{leg}: incomplete reduced energy matrix")
        if not all(sorted(l.tolist()) == list(range(windows)) for l in states):
            raise ValueError(f"{leg}: missing thermodynamic state")
        if not np.isfinite(checkpoint["positions"][:]).all():
            raise ValueError(f"{leg}: invalid positions")
        positions_shape = list(checkpoint["positions"].shape)
        last = int(data["last_iteration"][0])
    if frames != last + 1 or receipt["exit_code"] != 0 or windows != replicas or replicas != 11:
        raise ValueError(f"{leg}: run/checkpoint mismatch")
    j = json.loads((base / "result.json").read_text())
    res, = j["unit_results"].values()
    o = res["outputs"]
    if not isclose(o["production_iterations"], last):
        raise ValueError("Native estimate and trajectory disagree on iteration count")
    encoded = o["unit_mbar_overlap"]["matrix"]
    data = zstandard.ZstdDecompressor().decompress(encoded["bytes"]["latin-1"].encode("latin-1"))
    overlap = np.frombuffer(data, dtype=np.dtype(encoded["dtype"])).reshape(encoded["shape"])
    adjacent = np.minimum(np.diagonal(overlap, 1), np.diagonal(overlap, -1))
    return {"adjacent_mbar_overlap_bidirectional_min": adjacent.tolist(),
            "minimum_reported_adjacent_overlap": float(min(adjacent)),
            "overlap_interpretation": "two production frames per replica; sampling sufficiency unassessed",
            "windows": windows, "production_iterations": last, "saved_state_frames_including_initial": frames,
            "production_ps_per_replica": last * .004, "preproduction_equilibration_ps_per_replica": .004,
            "reduced_potential_shape": list(u.shape), "full_coordinate_shape": positions_shape,
            "process": receipt}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, nargs="?", default=Path(__file__).resolve().parent)
    root = parser.parse_args().root
    with tempfile.TemporaryDirectory() as temp:
        restored = Path(temp)
        for leg in ("complex", "solvent"):
            unpack(leg, restored / leg, root)
        out = {leg: leg_evidence(restored, leg) for leg in ("complex", "solvent")}
    if not out["complex"]["minimum_reported_adjacent_overlap"] < 0.03:
        raise ValueError("Recorded overlap failure could not be reproduced")
    out.update({"production_ready_edges": 0, "sampled_forward_edges_smoke_only": 1, "reverse_runs": 0,
                "independent_repeats_per_leg": 1, "cycles_tested": 0, "convergence": "unconverged_short_sampling_and_failed_complex_overlap_gate",
                "binding_ddG_kcal_mol": None, "binding_uncertainty": None})
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
