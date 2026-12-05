"""Choose from an existing native pose pool using geometric landmarks."""

import argparse
import json
import math
from pathlib import Path

from select_zinc_pose import NATIVE_RESULT, parse_atoms, read_models, read_score_header


NON_HEAVY_TYPES = {"H", "HD", "HS", "W", "G0", "G1", "G2", "G3"}


def read_serial(field, line_number):
    if not (1 <= len(field) <= 5 and field.isascii() and field.isdigit()):
        raise ValueError(f"Invalid atom serial at line {line_number}")
    return int(field)


def read_sites(text):
    sites = {}
    for number, line in enumerate(text.splitlines(), 1):
        fields = line.split()
        if not fields:
            continue
        if len(fields) != 4 and not (len(fields) == 6 and fields[4] == "shell"):
            raise ValueError(f"Invalid landmark at line {number}")
        serial = read_serial(fields[0], number)
        point = tuple(float(x) for x in fields[1:4])
        radius = float(fields[5]) if len(fields) == 6 else 0.0
        if (
            serial <= 0
            or serial in sites
            or not all(math.isfinite(x) for x in (*point, radius))
        ):
            raise ValueError(f"Invalid or repeated landmark at line {number}")
        if len(fields) == 6 and radius <= 0:
            raise ValueError(f"Expected a positive shell radius at line {number}")
        sites[serial] = point, radius
    if not sites:
        raise ValueError("Empty landmark file")
    return sites


def anchor_penalty(sites, coords):
    energy = 0.0
    for serial, (point, radius) in sites.items():
        d = math.dist(coords[serial], point)
        if radius:
            d = math.hypot(d, 1e-4) - math.hypot(radius, 1e-4)
        energy += 4 * d * d / (math.hypot(1, d) + 1)
    return energy / len(sites)


def read_assignments(text):
    """A line containing OR separates equally weighted, complete assignments."""
    blocks = [[]]
    for line in text.splitlines():
        if line.strip() == "OR":
            blocks.append([])
        else:
            blocks[-1].append(line)
    unique = {}
    for block in blocks:
        sites = read_sites("\n".join(block))
        key = tuple(sorted(sites.items()))
        unique.setdefault(key, sites)
    return list(unique.values())


def ensemble_penalty(alternatives, coords):
    values = [anchor_penalty(sites, coords) for sites in alternatives]
    if len(values) == 1:
        return values[0]
    lowest = min(values)
    tau = 0.6
    return lowest - tau * math.log(
        math.fsum(math.exp((lowest - e) / tau) for e in values) / len(values)
    )


def ranked_pool(text, sites):
    alternatives = [sites] if isinstance(sites, dict) else sites
    serials = {s for assignment in alternatives for s in assignment}
    rows = []
    for model, lines in read_models(text.splitlines()).items():
        # Only native Late headers specify the expected component ordering.
        if not lines or not lines[0].startswith(NATIVE_RESULT):
            raise ValueError("Use a native scored PDBQT pose pool")
        saved = read_score_header(model, lines)["native_score"]
        prefix = "REMARK INTER + INTRA:"
        if len(lines) < 2 or not lines[1].startswith(prefix):
            raise ValueError("Missing native INTER + INTRA in opening header")
        raw = float(lines[1][len(prefix) :])
        if not math.isfinite(raw):
            raise ValueError("Nonfinite raw native energy")
        atoms = parse_atoms(lines)
        if any(
            i not in atoms
            or atoms[i].atom_type in NON_HEAVY_TYPES
            for i in serials
        ):
            raise ValueError("Landmark must identify a real heavy atom in every model")
        bias = ensemble_penalty(alternatives, {i: atoms[i].xyz for i in serials})
        rows.append(
            {
                "model": model,
                "native_affinity": saved,
                "native_raw": raw,
                "landmark_penalty": bias,
                "guided_pose_score": raw + bias,
            }
        )
    if not rows:
        raise ValueError("Empty pose pool")

    def order(key):
        return [r["model"] for r in sorted(rows, key=lambda r: (r[key], r["model"]))]

    return {
        "poses": rows,
        "native_order": [r["model"] for r in rows],
        "guided_order": order("guided_pose_score"),
        "geometry_order": order("landmark_penalty"),
    }


def read_distance_limits(text):
    limits = []
    for number, line in enumerate(text.splitlines(), 1):
        fields = line.split()
        if not fields:
            continue
        if len(fields) != 5:
            raise ValueError(f"Expected 'serial x y z max_distance' at line {number}")
        serial = read_serial(fields[0], number)
        x, y, z, maximum = map(float, fields[1:])
        if serial <= 0 or maximum <= 0 or not all(map(math.isfinite, (x, y, z, maximum))):
            raise ValueError(f"Invalid distance limit at line {number}")
        limits.append((serial, (x, y, z), maximum))
    if not limits:
        raise ValueError("Empty distance limit file")
    return limits


def select_with_distance_limits(text, limits):
    """Return the first native pose satisfying every distance limit, with fallback."""
    poses = []
    for model, lines in read_models(text.splitlines()).items():
        if not lines or not lines[0].startswith(NATIVE_RESULT):
            raise ValueError("Use a native scored PDBQT pose pool")
        header = read_score_header(model, lines)
        atoms = parse_atoms(lines)
        distances = []
        for serial, point, _ in limits:
            if serial not in atoms or atoms[serial].atom_type in NON_HEAVY_TYPES:
                raise ValueError(f"Distance limit atom {serial} must be heavy in MODEL {model}")
            distances.append(math.dist(atoms[serial].xyz, point))
        poses.append(
            dict(
                model=model,
                native_rank=header["native_rank"],
                native_affinity=header["native_score"],
                distances_A=distances,
                passes_limits=all(
                    distance <= maximum
                    for distance, (_, _, maximum) in zip(distances, limits, strict=True)
                ),
            )
        )
    if not poses:
        raise ValueError("Empty pose pool")
    poses.sort(key=lambda pose: pose["native_rank"])
    first = poses[0]
    eligible = [pose for pose in poses if pose["passes_limits"]]
    selected = eligible[0] if eligible else first
    return dict(
        native_first_model=first["model"],
        native_first_affinity=first["native_affinity"],
        selected_model=selected["model"],
        selected_native_affinity=selected["native_affinity"],
        eligible_models=[pose["model"] for pose in eligible],
        fallback=not eligible,
        poses=poses,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pool", type=Path)
    parser.add_argument("sites", type=Path)
    parser.add_argument(
        "--hard-distance",
        action="store_true",
        help="select by distance limits (one 'serial x y z max_distance' per line)",
    )
    args = parser.parse_args()
    text = args.pool.read_text()
    sites = args.sites.read_text()
    result = (
        select_with_distance_limits(text, read_distance_limits(sites))
        if args.hard_distance
        else ranked_pool(text, read_assignments(sites))
    )
    print(json.dumps(result, indent=2, allow_nan=False))
