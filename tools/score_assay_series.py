"""Predict held-out ligands using measured analogues from one binding assay."""

import argparse
import csv
import sys
from functools import lru_cache
from pathlib import Path
from statistics import fmean

import numpy as np
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator

GAS_CONSTANT = 0.00198720425864083  # kcal mol^-1 K^-1


def fingerprints(smiles):
    generator = rdFingerprintGenerator.GetMorganGenerator(
        radius=2, fpSize=2048, includeChirality=True
    )
    return [generator.GetFingerprint(Chem.MolFromSmiles(s)) for s in smiles]


def similarity(queries, anchors):
    return np.array([DataStructs.BulkTanimotoSimilarity(q, anchors) for q in queries])


def predict(anchor_kernel, query_kernel, measured, anchor_priors, query_priors):
    """Each column is a prior in kcal/mol. A common intercept is fitted per column."""
    n = len(measured)
    if n == 0:
        return query_priors.copy()
    residuals = measured[:, None] - anchor_priors
    rhs = np.column_stack((np.ones(n), residuals))
    solution = np.linalg.solve(anchor_kernel + np.eye(n), rhs)
    offset = solution[:, 1:].sum(axis=0) / solution[:, 0].sum()
    coefficients = solution[:, 1:] - solution[:, :1] * offset
    return query_priors + offset + query_kernel @ coefficients


def series_estimates(
    anchor_kernel, query_kernel, measured, anchor_scores, query_scores, rt
):
    """Chemical, fixed-weight and donor-weighted energy predictions and fitted slope."""
    n = len(measured)
    if n < 2:
        slope = 1.0
    else:
        # Profile the assay intercept out of GLS before estimating the score coefficient.
        design = np.column_stack((np.ones(n), anchor_scores))
        solved = np.linalg.solve(anchor_kernel + np.eye(n), design)
        centered = solved[:, 1] - solved[:, 0] * solved[:, 1].sum() / solved[:, 0].sum()
        slope = float(
            np.clip((centered @ measured) / (centered @ anchor_scores + rt**2), 0, 1)
        )
    priors = np.column_stack((np.zeros(n), anchor_scores))
    queries = np.column_stack((np.zeros(len(query_scores)), query_scores))
    fixed = predict(anchor_kernel, query_kernel, measured, priors, queries)
    adaptive = fixed[:, 0] + slope * (fixed[:, 1] - fixed[:, 0])
    return np.column_stack((fixed, adaptive)), slope


@lru_cache
def quadrature(order):
    nodes, weights = np.polynomial.legendre.leggauss(order)
    return (nodes + 1) / 2, weights / 2


def noise_estimates(kernel, cross, measured, anchor_scores, query_scores, rt, order=24):
    """Return chemical and averaged predictions, posterior mean slope and signal fraction."""
    n = len(measured)
    if not n:
        # No assay calibration is possible. Only the native difference is available.
        return np.zeros_like(query_scores), query_scores.copy(), 1.0, np.nan
    h, weights = quadrature(order)
    eigenvalues, rotation = np.linalg.eigh(kernel)
    variance = 1 - h[:, None] + h[:, None] * eigenvalues
    precision = 1 / variance
    ones = rotation.sum(axis=0)
    residuals = np.column_stack((measured, measured - anchor_scores))
    rotated = rotation.T @ residuals
    intercept_precision = precision @ (ones**2)
    offsets = ((precision * ones) @ rotated) / intercept_precision[:, None]
    centered = rotated[None, :, :] - ones[None, :, None] * offsets[:, None, :]
    precision_residuals = precision[:, :, None] * centered
    rss = (precision_residuals * centered).sum(axis=1)
    # Integrate a flat offset and an inverse-gamma(1/2, (RT)^2/2) noise variance.
    log_mass = np.log(weights)[:, None] - 0.5 * (
        np.log(variance).sum(axis=1)[:, None]
        + np.log(intercept_precision)[:, None]
        + n * np.log(rt**2 + rss)
    )
    conditionals = (
        np.column_stack((np.zeros_like(query_scores), query_scores))[None, :, :]
        + offsets[:, None, :]
        + h[:, None, None] * ((cross @ rotation) @ precision_residuals)
    )
    posterior = np.exp(log_mass - np.logaddexp.reduce(log_mass.ravel()))
    chemistry_weights = np.exp(log_mass[:, 0] - np.logaddexp.reduce(log_mass[:, 0]))
    chemistry = chemistry_weights @ conditionals[:, :, 0]
    averaged = np.einsum("qb,qib->i", posterior, conditionals)
    return chemistry, averaged, posterior[:, 1].sum(), posterior.sum(axis=1) @ h


def read_table(path, measured, *, require_native=True, score_column=None):
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        raise ValueError(f"{path} contains no compounds")
    seen = set()
    required = ("target", "assay", "endpoint", "cid", "smiles")
    if score_column in (*required, "nM", "relation", "observed_kcal_mol", "analogue_group", "position"):
        raise ValueError(f"{score_column} is reserved for assay data and cannot be a score column")
    if require_native or score_column == "native":
        required += ("native",)
    if score_column and score_column != "native":
        required += (score_column,)
    for row in rows:
        for key in required:
            if not row.get(key):
                raise ValueError(f"{path} requires a value for {key}")
        mol = Chem.MolFromSmiles(row["smiles"])
        if mol is None:
            raise ValueError(f"Invalid SMILES for {row['cid']}")
        for atom in mol.GetAtoms():
            atom.SetAtomMapNum(0)
        row["smiles"] = Chem.MolToSmiles(mol)
        if row["smiles"] in seen:
            raise ValueError(f"Repeated molecular graph in {path}: {row['cid']}")
        seen.add(row["smiles"])
        if require_native or score_column == "native":
            row["native"] = float(row["native"])
            if not np.isfinite(row["native"]):
                raise ValueError("Native scores must be finite")
        if score_column and score_column != "native":
            row[score_column] = float(row[score_column])
            if not np.isfinite(row[score_column]):
                raise ValueError(f"Scores in {score_column} must be finite")
        if measured:
            if row.get("relation", "=") != "=":
                raise ValueError(
                    "Measured anchors require an exact (=) concentration"
                )
            row["nM"] = float(row["nM"])
            if not np.isfinite(row["nM"]) or row["nM"] <= 0:
                raise ValueError("Measured concentration in nM must be finite and positive")
    return rows


def native_energy_offset(measured_kcal, native_scores):
    """Fit an assay intercept that minimizes absolute error on the anchors."""
    return float(np.median(measured_kcal - native_scores))


def pairwise_l1_scale(measured, scores):
    """Fit a nonnegative coefficient by minimizing absolute pairwise error."""
    left, right = np.triu_indices(len(scores), 1)
    score_diff = scores[right] - scores[left]
    informative = score_diff != 0
    if not informative.any():
        raise ValueError("At least two anchors with distinct scores are required")
    score_diff = score_diff[informative]
    ratios = (measured[right] - measured[left])[informative] / score_diff
    weights = np.abs(score_diff)
    order = np.argsort(ratios)
    med = np.searchsorted(weights[order].cumsum(), weights.sum() / 2)
    return max(0.0, float(ratios[order[med]]))


def score_pairwise_series(anchors, queries, temperature, score_column="native",
                          allow_assay_transfer=False):
    assay_groups = [
        {(row["target"], row["assay"], row["endpoint"]) for row in table}
        for table in (anchors, queries)
    ]
    if any(len(groups) != 1 for groups in assay_groups):
        raise ValueError("Use one anchor assay and one query assay")
    (target, anchor_assay, endpoint), = assay_groups[0]
    (query_target, query_assay, query_endpoint), = assay_groups[1]
    if (target, endpoint) != (query_target, query_endpoint) or endpoint not in ("Ki", "Kd", "IC50"):
        raise ValueError("Anchor and query series require the same target and Ki, Kd or IC50 endpoint")
    if anchor_assay != query_assay and not allow_assay_transfer:
        raise ValueError("Different assays require --allow-assay-transfer")
    if {row["smiles"] for row in anchors} & {row["smiles"] for row in queries}:
        raise ValueError("Query and anchor molecular graphs overlap")

    measured = GAS_CONSTANT * temperature * np.log([row["nM"] for row in anchors])
    scores = np.array([row[score_column] for row in anchors])
    coefficient = pairwise_l1_scale(measured, scores)
    reference = queries[0]
    for query in queries:
        score = query[score_column]
        yield dict(
            target=target, assay=query_assay, endpoint=endpoint, cid=query["cid"],
            anchor_assay=anchor_assay, anchors=len(anchors), score_column=score_column,
            native=query["native"], raw_score_kcal_mol=score, pairwise_l1_scale=coefficient,
            relative_to_query_cid=reference["cid"],
            relative_score_kcal_mol=coefficient * (score - reference[score_column]),
        )


def position_groups(rows):
    groups = {}
    for row in rows:
        group, position = ((row.get(key) or "").strip() for key in ("analogue_group", "position"))
        if not group or not position:
            raise ValueError("Matched-position inputs require analogue_group and position")
        members = groups.setdefault(group, {})
        if position in members:
            raise ValueError(f"Repeated position {position} in analogue group {group}")
        members[position] = row
    return groups


def score_matched_positions(anchors, queries, temperature, *, reference=None,
                            score_column=None, reference_queries=None):
    """Transfer measured position differences between disjoint analogue groups."""
    assay_groups = {(row["target"], row["assay"], row["endpoint"]) for row in anchors + queries}
    if len(assay_groups) != 1 or next(iter(assay_groups))[2] not in ("Ki", "Kd", "IC50"):
        raise ValueError("Matched positions require the same target, assay and Ki, Kd or IC50 endpoint")
    target, assay, endpoint = assay_groups.pop()
    anchor_groups, query_groups = position_groups(anchors), position_groups(queries)
    if anchor_groups.keys() & query_groups.keys():
        raise ValueError("Matched-position anchor and query analogue groups overlap")
    query_graphs = {row["smiles"] for row in queries}
    if query_graphs & {row["smiles"] for row in anchors}:
        raise ValueError("Query and anchor molecular graphs overlap")
    reference_by_graph = {}
    if reference is not None:
        reference_assays = {(row["target"], row["assay"], row["endpoint"]) for row in reference}
        if len(reference_assays) != 1:
            raise ValueError("Use a single reference target and assay")
        ref_target, ref_assay, ref_endpoint = reference_assays.pop()
        if ref_target == target or ref_endpoint != endpoint or endpoint not in ("Ki", "Kd"):
            raise ValueError("Matched-position reference series require different targets and the same Ki or Kd endpoint")
        reference_by_graph = {row["smiles"]: row for row in reference}
        if reference_by_graph.keys() & query_graphs:
            raise ValueError("Matched-position reference measurements must exclude all query graphs")
    reference_query_by_graph = {}
    if reference_queries is not None:
        if {(row["target"], row["assay"], row["endpoint"]) for row in reference_queries} != {
            (ref_target, ref_assay, ref_endpoint)
        }:
            raise ValueError("Reference query scores require the reference target, assay and endpoint")
        reference_query_by_graph = {row["smiles"]: row for row in reference_queries}
        if reference_query_by_graph.keys() != query_graphs:
            raise ValueError("Reference query scores must cover the same query graphs")

    rt = GAS_CONSTANT * temperature
    for group, members in query_groups.items():
        if len(members) < 2:
            raise ValueError(f"Query analogue group {group} needs at least two positions")
        reference_position, query_reference = next(iter(members.items()))
        complete = [rows for rows in anchor_groups.values() if members.keys() <= rows.keys()]
        if reference is not None:
            complete = [rows for rows in complete
                        if all(rows[position]["smiles"] in reference_by_graph for position in members)]
        if not complete:
            raise ValueError(f"No complete training analogue group for query group {group}")
        for position, row in members.items():
            measured_gaps = []
            score_gaps = []
            for training in complete:
                start, end = training[reference_position], training[position]
                gap = np.log(end["nM"]) - np.log(start["nM"])
                if reference is not None:
                    ref_start, ref_end = (reference_by_graph[r["smiles"]] for r in (start, end))
                    gap -= np.log(ref_end["nM"]) - np.log(ref_start["nM"])
                measured_gaps.append(rt * gap)
                if score_column:
                    score_gap = end[score_column] - start[score_column]
                    if reference is not None:
                        score_gap -= ref_end[score_column] - ref_start[score_column]
                    score_gaps.append(score_gap)
            position_gap = fmean(measured_gaps)
            prediction = dict(target=target, assay=assay, endpoint=endpoint, cid=row["cid"],
                              analogue_group=group, position=position, training_groups=len(complete),
                              relative_to_query_cid=query_reference["cid"], relative_to_position=reference_position,
                              matched_position_kcal_mol=position_gap)
            if reference is not None:
                prediction.update(reference_target=ref_target, reference_assay=ref_assay)
            if score_column:
                query_gap = row[score_column] - query_reference[score_column]
                if reference is not None:
                    query_gap -= (reference_query_by_graph[row["smiles"]][score_column]
                                  - reference_query_by_graph[query_reference["smiles"]][score_column])
                prediction.update(score_column=score_column, raw_relative_kcal_mol=query_gap,
                                  position_plus_score_residual_kcal_mol=query_gap + position_gap - fmean(score_gaps))
            yield prediction


def predict_pic50(anchors, queries, *, reference=None, temperature=298.15, assay_offset=False,
                  assay_residual=False, assay_weighted_residual=False):
    """Interpolate pIC50 between chemical analogues measured in a single assay."""
    groups = {(r["target"], r["assay"], r["endpoint"]) for r in anchors + queries}
    if len(groups) != 1 or next(iter(groups))[2] != "IC50":
        raise ValueError("Use one target and one IC50 assay per call")
    if {r["smiles"] for r in queries} & {r["smiles"] for r in anchors}:
        raise ValueError("Query and anchor molecular graphs overlap")
    anchor_fp = fingerprints([r["smiles"] for r in anchors])
    cross = similarity(fingerprints([r["smiles"] for r in queries]), anchor_fp)
    kernel = similarity(anchor_fp, anchor_fp)
    observed = 9.0 - np.log10([r["nM"] for r in anchors])
    estimates = predict(
        kernel, cross, observed,
        np.zeros((len(anchors), 1)), np.zeros((len(queries), 1)),
    )
    rt = GAS_CONSTANT * temperature
    pic50_per_kcal = -1.0 / (rt * np.log(10.0))
    fit_residual = assay_residual or assay_weighted_residual
    uses_native = assay_offset or fit_residual
    if uses_native:
        measured = rt * np.log(1.0e-9 * np.array([r["nM"] for r in anchors]))
        anchor_native = np.array([r["native"] for r in anchors])
    if assay_offset:
        offset = native_energy_offset(measured, anchor_native)
    if fit_residual:
        query_native = np.array([r["native"] for r in queries])
        energies, weight = series_estimates(kernel, cross, measured, anchor_native, query_native, rt)
    if reference is not None:
        reference_by_graph = {row["smiles"]: row["nM"] for row in reference}
        transfer = reference_target_estimates(anchors, queries, reference, rt)
    for index, (row, estimate, best) in enumerate(zip(queries, estimates[:, 0], cross.max(axis=1))):
        prediction = dict(target=row["target"], assay=row["assay"], endpoint=row["endpoint"],
                          cid=row["cid"], anchors=len(anchors), best_tanimoto=best,
                          predicted_pIC50=estimate)
        if uses_native:
            prediction["native"] = row["native"]
        if assay_offset:
            calibrated = row["native"] + offset
            prediction.update(
                assay_offset_kcal=offset,
                offset_native_kcal=calibrated,
                offset_native_pIC50=calibrated * pic50_per_kcal,
            )
        if assay_residual:
            predicted_energy = energies[index, 1]
            prediction.update(
                assay_residual_kcal=predicted_energy,
                assay_residual_pIC50=predicted_energy * pic50_per_kcal,
            )
        if assay_weighted_residual:
            predicted_energy = energies[index, 2]
            prediction.update(
                assay_weighted_residual_kcal=predicted_energy,
                assay_weighted_residual_pIC50=predicted_energy * pic50_per_kcal,
                assay_residual_weight=weight,
            )
        if reference is not None:
            result = next(transfer)
            prediction.update(
                reference_target=result["reference_target"],
                reference_assay=result["reference_assay"],
                shared_anchors=result["shared_anchors"],
                reference_measured_pIC50=9.0 - np.log10(reference_by_graph[row["smiles"]]),
                reference_additive_pIC50=result["reference_additive_kcal"] * pic50_per_kcal,
                reference_docking_delta_pIC50=result["reference_cycle_kcal"] * pic50_per_kcal,
                reference_weighted_pIC50=result["reference_weighted_kcal"] * pic50_per_kcal,
                reference_weight=result["reference_weight"],
            )
        yield prediction


def reference_target_estimates(anchors, queries, reference, rt):
    """Transfer measured target differences with common anchors and one reference target."""
    groups = {(r["target"], r["assay"], r["endpoint"]) for r in reference}
    if len(groups) != 1:
        raise ValueError("Use a single reference target and assay")
    target, assay, endpoint = groups.pop()
    if target == queries[0]["target"] or endpoint != queries[0]["endpoint"]:
        raise ValueError("Reference series requires a different target and the same endpoint")
    by_graph = {r["smiles"]: r for r in reference}
    common = [(a, by_graph[a["smiles"]]) for a in anchors if a["smiles"] in by_graph]
    if not common:
        raise ValueError("The two target assays need a common measured anchor")

    measured = np.array([rt * np.log(a["nM"] / b["nM"]) for a, b in common])
    scores = np.array([a["native"] - b["native"] for a, b in common])
    x = scores - scores.mean()
    y = measured - measured.mean()
    weight = float(np.clip((x @ y) / (x @ x + rt**2), 0, 1))
    for query in queries:
        other = by_graph.get(query["smiles"])
        if other is None:
            raise ValueError(f"Missing reference-target measurement for {query['cid']}")
        base = rt * np.log(other["nM"] * 1e-9) + measured.mean()
        interaction = query["native"] - other["native"] - scores.mean()
        yield dict(reference_target=target, reference_assay=assay, shared_anchors=len(common),
                   reference_additive_kcal=base, reference_cycle_kcal=base + interaction,
                   reference_weight=weight, reference_weighted_kcal=base + weight * interaction)


def score_series(anchors, queries, temperature, assay_noise=False, assay_offset=False, reference=None):
    groups = {(r["target"], r["assay"], r["endpoint"]) for r in anchors + queries}
    if len(groups) != 1 or next(iter(groups))[2] not in ("Ki", "Kd"):
        raise ValueError("Use one target, assay and exact Ki or Kd endpoint per call")
    if {r["smiles"] for r in queries} & {r["smiles"] for r in anchors}:
        raise ValueError("Query and anchor molecular graphs overlap")
    anchor_fp = fingerprints([r["smiles"] for r in anchors])
    query_fp = fingerprints([r["smiles"] for r in queries])
    cross = similarity(query_fp, anchor_fp)
    rt = GAS_CONSTANT * temperature
    measured = rt * np.log(1.0e-9 * np.array([r["nM"] for r in anchors]))
    anchor_scores = np.array([r["native"] for r in anchors])
    args = (
        similarity(anchor_fp, anchor_fp),
        cross,
        measured,
        anchor_scores,
        np.array([r["native"] for r in queries]),
        rt,
    )
    predictions, slope = series_estimates(*args)
    if assay_offset:
        offset = native_energy_offset(measured, anchor_scores)
    if assay_noise:
        noise_chem, mixture, prob_dock, mean_signal = noise_estimates(*args)
    if reference is not None:
        transfer = reference_target_estimates(anchors, queries, reference, rt)
    for i, (row, (chemistry, calibrated, adaptive), best) in enumerate(
        zip(queries, predictions, cross.max(axis=1))
    ):
        prediction = {
            "target": row["target"],
            "assay": row["assay"],
            "endpoint": row["endpoint"],
            "cid": row["cid"],
            "anchors": len(anchors),
            "best_tanimoto": best,
            "native": row["native"],
            "chemistry_kcal": chemistry,
            "calibrated_kcal": calibrated,
            "donor_weight": slope,
            "weighted_kcal": adaptive,
        }
        if assay_offset:
            prediction.update(assay_offset_kcal=offset, offset_native_kcal=row["native"] + offset)
        if assay_noise:
            prediction.update(
                noise_chemistry_kcal=noise_chem[i],
                noise_mixture_kcal=mixture[i],
                mixture_prob_docking=prob_dock,
                mixture_mean_signal=mean_signal,
            )
        if reference is not None:
            prediction.update(next(transfer))
        yield prediction


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "anchors", type=Path, help="CSV including exact measured concentration in column nM"
    )
    parser.add_argument("queries", type=Path,
                        help="query CSV (native scores required for Ki/Kd, offsets, residuals and reference series)")
    parser.add_argument("--ic50", action="store_true",
                        help="predict pIC50 from structural analogues measured in the same IC50 assay")
    parser.add_argument(
        "--temperature", type=float, default=298.15, help="kelvin (default 298.15)"
    )
    parser.add_argument(
        "--assay-offset",
        action="store_true",
        help="also align the native energy scale by the median residual on the assay anchors",
    )
    parser.add_argument(
        "--assay-residual",
        action="store_true",
        help="for IC50, also predict from native scores and chemical interpolation of assay anchor residuals",
    )
    parser.add_argument(
        "--assay-weighted-residual",
        action="store_true",
        help="for IC50, also predict with the native score weight estimated from the measured assay anchors",
    )
    parser.add_argument(
        "--assay-noise",
        action="store_true",
        help="add estimates that marginalize the chemical signal fraction within this assay",
    )
    parser.add_argument("--reference-series", type=Path,
                        help="CSV of matched measurements on another target")
    parser.add_argument("--reference-queries", type=Path,
                        help="second-target query scores for --matched-position with --score-column")
    parser.add_argument(
        "--pairwise-l1-scale", action="store_true",
        help="fit a nonnegative scale on measured pair differences and output relative query scores",
    )
    parser.add_argument("--matched-position", action="store_true",
                        help="transfer relative position effects from complete measured analogue groups")
    parser.add_argument(
        "--score-column",
        help="computational score column for --matched-position or --pairwise-l1-scale (latter defaults to native)",
    )
    parser.add_argument(
        "--allow-assay-transfer", action="store_true",
        help="allow different anchor and query assays with the same target and endpoint in pairwise scale mode",
    )
    args = parser.parse_args()
    if not np.isfinite(args.temperature) or args.temperature <= 0:
        parser.error("Temperature must be positive and finite")
    if args.ic50 and args.assay_noise:
        parser.error("--assay-noise requires Ki/Kd")
    if args.assay_residual and not args.ic50:
        parser.error("--assay-residual requires --ic50")
    if args.assay_weighted_residual and not args.ic50:
        parser.error("--assay-weighted-residual requires --ic50")
    if args.pairwise_l1_scale and any(
        (args.ic50, args.assay_noise, args.assay_offset, args.assay_residual,
         args.assay_weighted_residual, args.reference_series, args.matched_position)
    ):
        parser.error("--pairwise-l1-scale is a separate prediction mode")
    if args.matched_position and any((args.ic50, args.assay_noise, args.assay_offset,
                                      args.assay_residual, args.assay_weighted_residual)):
        parser.error("--matched-position is a separate prediction mode")
    if args.score_column and not (args.pairwise_l1_scale or args.matched_position):
        parser.error("--score-column requires --matched-position or --pairwise-l1-scale")
    if args.allow_assay_transfer and not args.pairwise_l1_scale:
        parser.error("--allow-assay-transfer requires --pairwise-l1-scale")
    if args.reference_queries and not (args.matched_position and args.reference_series and args.score_column):
        parser.error("--reference-queries requires --matched-position, --reference-series and --score-column")
    if args.matched_position and args.reference_series and args.score_column and not args.reference_queries:
        parser.error("Cross-target matched-position score comparisons require --reference-queries")
    try:
        require_native = not args.matched_position and (
            not args.ic50 or args.assay_offset or args.assay_residual
            or args.assay_weighted_residual or args.reference_series is not None
        )
        score_column = args.score_column or "native"
        selected_column = score_column if args.pairwise_l1_scale else args.score_column
        anchors = read_table(args.anchors, True, require_native=require_native, score_column=selected_column)
        queries = read_table(args.queries, False, require_native=require_native, score_column=selected_column)
        reference = (read_table(args.reference_series, True, require_native=require_native,
                                score_column=selected_column) if args.reference_series else None)
        if args.pairwise_l1_scale:
            rows = list(score_pairwise_series(anchors, queries, args.temperature, score_column,
                                              args.allow_assay_transfer))
        elif args.matched_position:
            reference_queries = (read_table(args.reference_queries, False, require_native=False,
                                            score_column=args.score_column) if args.reference_queries else None)
            rows = list(score_matched_positions(anchors, queries, args.temperature, reference=reference,
                                                score_column=args.score_column, reference_queries=reference_queries))
        elif args.ic50:
            rows = list(predict_pic50(anchors, queries, reference=reference, temperature=args.temperature,
                                      assay_offset=args.assay_offset, assay_residual=args.assay_residual,
                                      assay_weighted_residual=args.assay_weighted_residual))
        else:
            rows = list(score_series(
                anchors, queries, args.temperature, assay_noise=args.assay_noise,
                assay_offset=args.assay_offset,
                reference=reference,
            ))
    except (KeyError, ValueError) as error:
        parser.error(str(error))
    writer = csv.DictWriter(sys.stdout, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
