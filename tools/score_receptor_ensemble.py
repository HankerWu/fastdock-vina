#!/usr/bin/env python3
"""Run native docking on prepared receptor states and summarize affinity scores."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import fcntl
import json
import math
from pathlib import Path
import platform
from statistics import fmean
import sys
from time import monotonic
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmarks" / "diverse100"))
import run as native_runner

GAS_CONSTANT_KCAL = 0.00198720425864


def parse_top_score(path):
    """Read the first native score from a complete first MODEL in a docking pool."""
    value = None
    with path.open() as stream:
        for line in stream:
            if line.startswith("REMARK VINA RESULT:"):
                value = float(line.split()[3])
            elif line.startswith("ENDMDL"):
                if value is not None and math.isfinite(value):
                    return value
                break
    raise ValueError(f"Missing finite native first-pose score in {path}")


def normalized_populations(values):
    if len(values) < 2 or any(not math.isfinite(p) or p < 0 for p in values):
        raise ValueError("Expected at least two finite non-negative state populations")
    total = math.fsum(values)
    if not math.isclose(total, 1.0):
        raise ValueError("State populations must sum to one")
    return tuple(p / total for p in values)


def soft_minimum(scores, populations, rt):
    # Center at the smallest score with nonzero population for numerical stability.
    active = [(s, p) for s, p in zip(scores, populations, strict=True) if p > 0]
    center = min(s for s, _ in active)
    weights = [p * math.exp(-(s - center) / rt) if p > 0 else 0.0
               for s, p in zip(scores, populations, strict=True)]
    mass = math.fsum(weights)
    return center - rt * math.log(mass), [w / mass for w in weights]


def summarize_states(scores, populations, temperature_K):
    """Combine the state scores for one search seed, in kcal/mol."""
    if len(scores) < 2 or len(scores) != len(populations) or any(not math.isfinite(s) for s in scores):
        raise ValueError("Expected at least two finite scores and one population per score")
    if not math.isfinite(temperature_K) or temperature_K <= 0:
        raise ValueError("Temperature must be finite and positive")
    populations = normalized_populations(populations)
    rt = GAS_CONSTANT_KCAL * temperature_K
    score, fractions = soft_minimum(scores, populations, rt)
    return {
        "population": score,
        "arithmetic": math.fsum(p * s for p, s in zip(populations, scores)),
        "equal": soft_minimum(scores, (1 / len(scores),) * len(scores), rt)[0],
        "mean_unweighted": fmean(scores),
        "minimum": min(scores),
    }, fractions


def cross_seed_equal_score(first_scores, second_scores, temperature_K):
    """Apply equal-prior state weights from one search pair to the other pair."""
    rt = GAS_CONSTANT_KCAL * temperature_K
    prior = (0.5, 0.5)
    first_score, first_fractions = soft_minimum(first_scores, prior, rt)
    second_score, second_fractions = soft_minimum(second_scores, prior, rt)
    correction = math.fsum(
        (first_weight - second_weight) * (second_energy - first_energy)
        for first_weight, second_weight, first_energy, second_energy in
        zip(first_fractions, second_fractions, first_scores, second_scores, strict=True)
    )
    return fmean((first_score, second_score)) + correction / 2


def fit_state_contrast_weight(first_group_scores, second_group_scores):
    """Estimate a state-contrast weight from paired search scores without activity labels."""
    contrasts = []
    for first, second in zip(first_group_scores, second_group_scores, strict=True):
        first_state_0, first_state_1 = first
        second_state_0, second_state_1 = second
        contrasts.append((first_state_0 - first_state_1, second_state_0 - second_state_1))
    if not contrasts or any(not math.isfinite(value) for row in contrasts for value in row):
        raise ValueError("Expected paired finite two-state search scores for at least one ligand")
    signal_plus_noise = fmean(((first + second) / 2) ** 2 for first, second in contrasts)
    noise = fmean(((first - second) / 2) ** 2 for first, second in contrasts)
    return max(0.0, min(1.0, 1.0 - noise / signal_plus_noise)) if signal_plus_noise else 0.0


def state_contrast_score(first_group_scores, second_group_scores, weight, temperature_K):
    """Apply an externally estimated contrast weight to a ligand's two mean state scores."""
    state_0, state_1 = map(fmean, zip(first_group_scores, second_group_scores, strict=True))
    mean = fmean((state_0, state_1))
    half_gap = weight * (state_0 - state_1) / 2
    return soft_minimum((mean + half_gap, mean - half_gap), (0.5, 0.5),
                        GAS_CONSTANT_KCAL * temperature_K)[0]


def exclusive_cofactor_penalty(concentration_M, kd_M, temperature_K):
    """Return the kcal/mol penalty for binding only to cofactor-free receptor."""
    for name, value in (("concentration_M", concentration_M), ("kd_M", kd_M),
                        ("temperature_K", temperature_K)):
        if type(value) not in (int, float) or not 0 <= value <= sys.float_info.max:
            raise ValueError(f"{name} must be a finite nonnegative number")
    if kd_M == 0 or temperature_K == 0:
        raise ValueError("kd_M and temperature_K must be positive")
    ratio = concentration_M / kd_M
    log_occupancy = (math.log1p(ratio) if math.isfinite(ratio)
                     else math.log(concentration_M) - math.log(kd_M))
    return GAS_CONSTANT_KCAL * temperature_K * log_occupancy


def load_config(path, mode, repeat_static):
    raw = json.loads(path.read_text())
    required = {"ligand", "center_A", "size_A", "seeds"}
    optional = {"static_receptor", "states", "static_repeat_seeds", "sensitivity_populations",
                "exhaustiveness", "max_evals", "num_modes", "energy_range", "temperature_K",
                "receptor_preparation", "affinity_pose_selection", "exclusive_cofactor"}
    if not required <= raw.keys() or raw.keys() - required - optional:
        raise ValueError("Missing required configuration fields or unexpected keys")
    config = dict(exhaustiveness=8, max_evals=0, num_modes=9,
                  energy_range=3.0, temperature_K=298.15)
    config.update(raw)
    for key, minimum in (("exhaustiveness", 1), ("max_evals", 0), ("num_modes", 1)):
        if type(config[key]) is not int or config[key] < minimum:
            raise ValueError(f"{key} must be an integer of at least {minimum}")
    for key in ("energy_range", "temperature_K"):
        if not math.isfinite(config[key]) or config[key] <= 0:
            raise ValueError(f"{key} must be finite and positive")
    for key in ("center_A", "size_A"):
        values = config[key]
        if len(values) != 3 or any(not math.isfinite(v) for v in values):
            raise ValueError(f"{key} needs three finite numbers")
    if min(config["size_A"]) <= 0:
        raise ValueError("Box dimensions must be positive")
    seeds = config["seeds"]
    if not seeds or any(type(s) is not int or not 1 <= s <= 2147483647 for s in seeds) or len(set(seeds)) != len(seeds):
        raise ValueError("seeds must be distinct positive signed 32-bit integers")

    def input_path(key, value, kind="PDBQT file"):
        if not value:
            raise ValueError(f"{key} must name a {kind}")
        target = (path.parent / value).resolve(strict=True)
        if not target.is_file():
            raise ValueError(f"{key} must name a {kind}")
        return str(target)

    config["ligand"] = input_path("ligand", config["ligand"])
    if mode in {"static", "both"} or repeat_static:
        config["static_receptor"] = input_path("static_receptor", config.get("static_receptor"))
    if "exclusive_cofactor" in config:
        cofactor = config["exclusive_cofactor"]
        if mode not in {"static", "both"}:
            raise ValueError("exclusive_cofactor requires a static search")
        if not isinstance(cofactor, dict) or cofactor.keys() != {"concentration_M", "kd_M"}:
            raise ValueError("exclusive_cofactor requires concentration_M and kd_M")
    run_affinity = mode in {"affinity", "both"}
    if "affinity_pose_selection" in config and config["affinity_pose_selection"] != "late":
        raise ValueError("affinity_pose_selection must be 'late' when explicitly configured")
    if run_affinity or repeat_static:
        states = config.get("states", [])
        if repeat_static and len(states) != 2:
            raise ValueError("static repeat requires exactly two configured states")
        if len(states) < 2:
            raise ValueError("affinity requires at least two configured states")
        populations = normalized_populations([state["population"] for state in states])
        config["states"] = [dict(population=p) for p in populations]
        if run_affinity:
            for state, resolved in zip(states, config["states"]):
                resolved["receptor"] = input_path("state receptor", state["receptor"])
                if "search_seeds" in state:
                    state_seeds = state["search_seeds"]
                    if (not isinstance(state_seeds, list) or len(state_seeds) != len(seeds)
                            or any(type(s) is not int or not 1 <= s <= 2147483647 for s in state_seeds)
                            or len(set(state_seeds)) != len(state_seeds)):
                        raise ValueError("state search_seeds needs one distinct positive signed 32-bit seed per primary seed")
                    resolved["search_seeds"] = state_seeds
                if "search_anchor" in state:
                    resolved["search_anchor"] = input_path(
                        "state search_anchor", state["search_anchor"], "search anchor file"
                    )
        for values in config.get("sensitivity_populations", {}).values():
            if len(values) != len(states):
                raise ValueError("sensitivity populations need one value per configured state")
            normalized_populations(values)
    if repeat_static:
        repeats = config.get("static_repeat_seeds", [])
        if len(repeats) != len(seeds) or len(set(seeds + repeats)) != 2 * len(seeds) or any(
            type(s) is not int or not 1 <= s <= 2147483647 for s in repeats
        ):
            raise ValueError("static_repeat_seeds needs one new distinct positive signed 32-bit seed per primary seed")
    return config


def searches(config, mode, repeat_static):
    """Define separately accountable matched-budget searches for each seed."""
    depth = config["exhaustiveness"]
    static_depth = len(config["states"]) * depth if mode == "both" else 2 * depth
    for index, seed in enumerate(config["seeds"]):
        if mode in {"static", "both"}:
            yield seed, "static_full", config["static_receptor"], seed, static_depth, None
        if mode in {"affinity", "both"}:
            for state_index, state in enumerate(config["states"]):
                state_seed = state.get("search_seeds", config["seeds"])[index]
                yield seed, f"state_{state_index}", state["receptor"], state_seed, depth, state.get("search_anchor")
        if repeat_static:
            yield seed, "static_split_0", config["static_receptor"], seed, depth, None
            yield seed, "static_split_1", config["static_receptor"], config["static_repeat_seeds"][index], depth, None


def search_flags(config, arm, depth, anchor):
    flags = ["--scoring", "vina", "--exhaustiveness", str(depth)]
    for key in ("max_evals", "num_modes", "energy_range"):
        flags += [f"--{key}", str(config[key])]
    if anchor or (arm.startswith("state_") and config.get("affinity_pose_selection") == "late"):
        flags += ["--pose_selection", "late"]
    if anchor:
        flags += ["--search_anchor", anchor]
    return flags


def option_values(flags):
    return dict(zip(flags[::2], flags[1::2], strict=True))


def read_reference_searches(directory, work, config, box, inventory, specification):
    """Match completed reference searches to the current query's state and seed schedule."""
    directory = directory.resolve(strict=True)
    summary = json.loads((directory / "scores.json").read_text())
    ref_rows = [row for row in summary["searches"] if row["arm"].startswith("state_")]
    expected = {(primary_seed, arm): (receptor, seed, depth, anchor)
                for primary_seed, arm, receptor, seed, depth, anchor in work if arm.startswith("state_")}
    reference = {}
    for row in ref_rows:
        key = row["primary_seed"], row["arm"]
        if key not in expected or key in reference:
            raise ValueError(f"Unexpected or repeated reference state search for {key}")
        receptor, seed, depth, anchor = expected[key]
        receipt_path = directory / row["receipt"]
        receipt = json.loads(receipt_path.read_text())
        options = option_values(receipt["options"])
        wanted = option_values(search_flags(config, row["arm"], depth, anchor))
        if anchor:
            # The content identifies an anchor independently of its location.
            wanted["--search_anchor"] = options.get("--search_anchor")
        numeric_options = {"--cpu": 1, "--seed": seed, "--energy_range": config["energy_range"],
                           **{f"--{name}": value for name, value in box.items()}}
        fields = dict(engine="fastdock-pro", regime=row.get("physical_arm", row["arm"]), seed=seed,
                      source_commit=specification["commit"], elf_sha256=specification["hash"],
                      receptor_sha256=inventory[receptor], status="ok")
        if (row["status"] != "ok" or row["seed"] != seed or row["trajectories_requested"] != depth
                or any(receipt.get(name) != value for name, value in fields.items())
                or receipt.get("search_anchor_sha256") != inventory.get(anchor)
                or options.keys() != wanted.keys() | numeric_options.keys()
                or any(options[name] != value for name, value in wanted.items() if name not in numeric_options)
                or any(float(options[name]) != value for name, value in numeric_options.items())):
            raise ValueError(f"Reference search settings differ from the query for {key}")
        pose = directory / "data" / receipt["pose"]
        if (pose != directory / row["pose"] or native_runner.sha(pose) != receipt["pose_sha256"]):
            raise ValueError(f"Reference pose does not match its search receipt for {key}")
        score = parse_top_score(pose)
        if score != row["score_kcal_mol"]:
            raise ValueError(f"Reference first-pose score does not match scores.json for {key}")
        reference[key] = dict(score_kcal_mol=score, receipt=str(receipt_path),
                              cpu_s=receipt["cpu_s"], wall_s=receipt["wall_s"],
                              trajectories_requested=depth)
    if reference.keys() != expected.keys():
        raise ValueError("Reference run must contain every query state and seed combination")
    return reference


def publish_text(path, text):
    temporary = path.with_suffix(".tmp")
    temporary.write_text(text)
    temporary.replace(path)


def run(config, binary, revision, out, mode, repeat_static, workers, timeout, *, resume=False, **scoring):
    out = out.resolve()
    locks = out.parent / ".search-locks"
    locks.mkdir(exist_ok=True)
    with (locks / f"{out.name}.lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise ValueError(f"An active writer owns {out}") from error
        return run_owned(config, binary, revision, out, mode, repeat_static, workers, timeout,
                         resume=resume, **scoring)


def run_owned(config, binary, revision, out, mode, repeat_static, workers, timeout, *, resume,
        cross_seed_affinity=False, state_contrast_weight=None, reference_run=None,
        reference_bound_state_prior=None, reference_activity_nm=None):
    cofactor_penalty = None
    if "exclusive_cofactor" in config:
        cofactor_penalty = exclusive_cofactor_penalty(
            **config["exclusive_cofactor"], temperature_K=config["temperature_K"])
    if state_contrast_weight is not None and not 0 <= state_contrast_weight <= 1:
        raise ValueError("state contrast weight must be finite and between zero and one")
    if cross_seed_affinity or state_contrast_weight is not None:
        model = "cross-seed affinity" if cross_seed_affinity else "state contrast scoring"
        if mode not in {"affinity", "both"} or len(config["seeds"]) != 2:
            raise ValueError(f"{model} requires affinity or both mode and exactly two seed groups")
        if len(config["states"]) != 2:
            raise ValueError(f"{model} requires exactly two configured states")
        first_group, second_group = (
            {state.get("search_seeds", config["seeds"])[index] for state in config["states"]}
            for index in range(2)
        )
        if first_group & second_group:
            raise ValueError(f"{model} requires disjoint actual seeds between the two groups")
    reference = None
    if reference_run is not None:
        if mode not in {"affinity", "both"}:
            raise ValueError("Reference scoring requires affinity or both mode")
        n_states = len(config["states"])
        reference_prior = normalized_populations(
            reference_bound_state_prior if reference_bound_state_prior is not None else [1 / n_states] * n_states)
        if len(reference_prior) != n_states:
            raise ValueError("Reference prior needs one value per configured state")
        if reference_activity_nm is not None and (
                not math.isfinite(reference_activity_nm) or reference_activity_nm <= 0):
            raise ValueError("Reference activity in nM must be finite and positive")
    elif reference_bound_state_prior is not None or reference_activity_nm is not None:
        raise ValueError("Reference prior and activity require a reference run")
    out = out.resolve()
    results_root = out / "data"
    work = list(searches(config, mode, repeat_static))
    ligand = config["ligand"]
    inputs = dict.fromkeys([ligand, *(receptor for _, _, receptor, _, _, _ in work)])
    anchors = {anchor for _, _, _, _, _, anchor in work if anchor}
    inventory = {name: native_runner.sha(Path(name)) for name in (*inputs, *anchors)}
    resolved = dict(config, mode=mode, repeat_static=repeat_static, binary=str(binary),
                    revision=revision, workers=workers, timeout_s=timeout)
    if cross_seed_affinity:
        resolved["cross_seed_affinity"] = True
    if state_contrast_weight is not None:
        resolved["state_contrast_weight"] = state_contrast_weight
    if anchors:
        resolved["states"] = [
            dict(state, search_anchor_sha256=inventory[state["search_anchor"]], pose_selection="late")
            if "search_anchor" in state else state
            for state in config["states"]
        ]
    specification = dict(path=binary, hash=native_runner.sha(binary), commit=revision, flags=[])
    box = {f"{field}_{axis}": value for field in ("center", "size")
           for axis, value in zip("xyz", config[f"{field}_A"])}
    if reference_run is not None:
        reference = read_reference_searches(reference_run, work, config, box, inventory, specification)
        resolved["reference_run"] = str(reference_run.resolve())
        resolved["reference_bound_state_prior"] = reference_prior
        if reference_activity_nm is not None:
            resolved["reference_activity_nm"] = reference_activity_nm
    config_path = out / "resolved_config.json"
    resolved_text = json.dumps(resolved, indent=2, allow_nan=False) + "\n"
    identity_path = out / "input_identity.json"
    identity = dict(elf_sha256=specification["hash"], source_commit=revision, inputs=inventory)
    reused = set()
    if resume:
        if (out / "scores.json").exists():
            raise ValueError(f"{out}: scores.json is already present")
        if config_path.read_text() != resolved_text:
            raise ValueError(f"{out}: resume parameters differ from resolved_config.json")
        if identity_path.is_file() and json.loads(identity_path.read_text()) != identity:
            raise ValueError(f"{out}: resume input or executable identity differs")
    else:
        out.mkdir()
        publish_text(config_path, resolved_text)
    resolved_hash = native_runner.sha(config_path)
    results_root.mkdir(exist_ok=resume)
    if resume:
        searches_by_task = {
            f"{primary_seed}-{arm}": (receptor, anchor)
            for primary_seed, arm, receptor, _, _, anchor in work
        }
        for path in results_root.glob("jobs/*/*/receipt.json"):
            if len(path.parent.name) != 64:
                continue  # Ignore temporary directories left by killed jobs.
            record = json.loads(path.read_text())
            if path.parent.name != record["key"]:
                raise ValueError(f"{path}: saved search key does not match its directory")
            task_id = record["task_id"]
            receptor, anchor = searches_by_task[task_id]
            expected = dict(protocol_sha256=resolved_hash, elf_sha256=specification["hash"],
                            source_commit=revision, receptor_sha256=inventory[receptor],
                            ligand_sha256=inventory[ligand], search_anchor_sha256=inventory[anchor] if anchor else None)
            if any(record.get(key) != value for key, value in expected.items()) or not native_runner.verify_cache(
                    results_root, record):
                raise ValueError(f"{path}: saved search input, executable, or output identity differs")
            reused.add(record["key"])
    if not identity_path.is_file():
        publish_text(identity_path, json.dumps(identity, indent=2, allow_nan=False) + "\n")
    runner = SimpleNamespace(engines={"fastdock-pro": specification}, data=Path("/"), out=results_root,
                             host=platform.node(), timeout=timeout, protocol_id=resolved_hash)

    def execute(item):
        primary_seed, arm, receptor, seed, depth, anchor = item
        flags = search_flags(config, arm, depth, anchor)
        task = dict(task_id=f"{primary_seed}-{arm}", receptor=receptor, ligand=ligand, **box)
        if anchor:
            task["search_anchor"] = anchor
        result = native_runner.run_one(task, "fastdock-pro", seed, arm, flags,
                                       resolved_hash, inventory, runner)
        relative_pose = "data/" + result["pose"] if result["pose"] else None
        row = dict(primary_seed=primary_seed, arm=arm, seed=seed, trajectories_requested=depth,
                   score_kcal_mol=None, pose=relative_pose,
                   receipt=f"data/{Path(result['log']).parent}/receipt.json",
                   cpu_s=result["cpu_s"], wall_s=result["wall_s"], status=result["status"])
        if resume:
            row["cache_reused"] = result["key"] in reused
        if result["status"] == "ok":
            try:
                row["score_kcal_mol"] = parse_top_score(out / relative_pose)
            except ValueError as error:
                row.update(status="invalid_score", error=str(error))
        return row

    def physical_key(item):
        _, arm, receptor, seed, depth, anchor = item
        return receptor, seed, tuple(search_flags(config, arm, depth, anchor))

    # Ligand, box, executable, and all other runner settings are common to this run.
    scheduled = {}
    keys = [physical_key(item) for item in work]
    for item, key in zip(work, keys, strict=True):
        scheduled.setdefault(key, item)
    start = monotonic()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        completed = dict(zip(scheduled, pool.map(execute, scheduled.values()), strict=True))
    rows = []
    for item, key in zip(work, keys, strict=True):
        primary_seed, arm, *_ = item
        physical = completed[key]
        if item != scheduled[key]:
            rows.append(dict(physical, primary_seed=primary_seed, arm=arm,
                             physical_primary_seed=physical["primary_seed"], physical_arm=physical["arm"]))
        else:
            rows.append(physical)
    seeds = []
    state_arms = [f"state_{i}" for i in range(len(config["states"]))] if mode != "static" else []
    weights = [state["population"] for state in config["states"]] if state_arms or repeat_static else []
    for seed in config["seeds"]:
        selected = {row["arm"]: row for row in rows
                    if row["primary_seed"] == seed and row["status"] == "ok"}
        scores = {}
        record = dict(seed=seed, scores_kcal_mol=scores)
        if "static_full" in selected:
            scores["native"] = selected["static_full"]["score_kcal_mol"]
            if cofactor_penalty is not None:
                scores["cofactor_adjusted_native"] = scores["native"] + cofactor_penalty
            record["static_pose_pool"] = selected["static_full"]["pose"]
        if state_arms and all(arm in selected for arm in state_arms):
            energies = [selected[arm]["score_kcal_mol"] for arm in state_arms]
            combined, fractions = summarize_states(energies, weights, config["temperature_K"])
            scores.update(combined)
            scores.update(zip(state_arms, energies, strict=True))
            record["state_fractions"] = fractions
            record["population_sensitivity_kcal_mol"] = {
                name: summarize_states(energies, values, config["temperature_K"])[0]["population"]
                for name, values in config.get("sensitivity_populations", {}).items()
            }
        if {"static_split_0", "static_split_1"} <= selected.keys():
            split = [selected[f"static_split_{index}"]["score_kcal_mol"] for index in range(2)]
            scores["static_repeat"] = summarize_states(split, weights, config["temperature_K"])[0]["population"]
        seeds.append(record)
    means = {method: fmean(record["scores_kcal_mol"][method] for record in seeds)
             for method in seeds[0]["scores_kcal_mol"]
             if all(method in record["scores_kcal_mol"] for record in seeds)}
    if "equal" in means and (cross_seed_affinity or state_contrast_weight is not None):
        first_scores, second_scores = (
            [record["scores_kcal_mol"][state] for state in ("state_0", "state_1")]
            for record in seeds
        )
        if cross_seed_affinity:
            means["cross_seed_equal"] = cross_seed_equal_score(first_scores, second_scores, config["temperature_K"])
        if state_contrast_weight is not None:
            means["state_contrast"] = state_contrast_score(first_scores, second_scores,
                                                            state_contrast_weight, config["temperature_K"])
    groups = {
        name: dict(searches=len(arms), trajectories_requested=sum(row["trajectories_requested"] for row in arms),
                   cpu_s=math.fsum(row["cpu_s"] for row in arms),
                   search_wall_s_sum=math.fsum(row["wall_s"] for row in arms))
        for name, prefix in [("static", "static_full"), ("affinity", "state_"), ("static_repeat", "static_split_")]
        if (arms := [row for row in rows if row["arm"].startswith(prefix)])
    }
    complete = all(row["status"] == "ok" for row in rows)
    physical_cost = dict(searches=len(completed),
                         trajectories_requested=sum(row["trajectories_requested"] for row in completed.values()),
                         cpu_s=math.fsum(row["cpu_s"] for row in completed.values()),
                         search_wall_s_sum=math.fsum(row["wall_s"] for row in completed.values()))
    summary = dict(status="ok" if complete else "incomplete", scores_kcal_mol=means,
                   by_seed=seeds, searches=rows, cost_by_arm=groups, physical_cost=physical_cost,
                   elapsed_search_wall_s=monotonic() - start,
                   receptor_preparation=config.get("receptor_preparation"))
    if cofactor_penalty is not None:
        summary["exclusive_cofactor_penalty_kcal_mol"] = cofactor_penalty
    if resume:
        cached = sum(row["cache_reused"] for row in completed.values())
        summary["recovery"] = dict(reused_searches=cached, new_searches=len(completed) - cached)
    if reference is not None:
        rt = GAS_CONSTANT_KCAL * config["temperature_K"]
        reference_costs = {row["receipt"]: row for row in reference.values()}.values()
        reference_summary = dict(
            reused_cost=dict(searches=len(reference_costs),
                             trajectories_requested=sum(row["trajectories_requested"] for row in reference_costs),
                             cpu_s=math.fsum(row["cpu_s"] for row in reference_costs),
                             search_wall_s_sum=math.fsum(row["wall_s"] for row in reference_costs)),
            by_seed=[])
        for record in seeds:
            scores = record["scores_kcal_mol"]
            if all(arm in scores for arm in state_arms):
                ref = [reference[record["seed"], arm] for arm in state_arms]
                deltas = [scores[arm] - row["score_kcal_mol"] for arm, row in zip(state_arms, ref, strict=True)]
                relative, _ = soft_minimum(deltas, reference_prior, rt)
                reference_summary["by_seed"].append(dict(
                    seed=record["seed"], relative_kcal_mol=relative,
                    states={arm: dict(reference_kcal_mol=row["score_kcal_mol"], difference_kcal_mol=delta,
                                      receipt=row["receipt"])
                            for arm, row, delta in zip(state_arms, ref, deltas, strict=True)}))
        if len(reference_summary["by_seed"]) == len(seeds):
            relative = fmean(row["relative_kcal_mol"] for row in reference_summary["by_seed"])
            reference_summary["relative_kcal_mol"] = relative
            if reference_activity_nm is not None:
                measured = rt * (math.log(reference_activity_nm) - 9 * math.log(10))
                reference_summary["calibrated_kcal_mol"] = relative + measured
        summary["same_assay_reference"] = reference_summary
    publish_text(out / "scores.json", json.dumps(summary, indent=2, allow_nan=False) + "\n")
    return complete


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path, help="JSON configuration; input paths are relative to this file")
    parser.add_argument("--vina", type=Path, required=True, help="Path to the FastDock Vina Pro binary")
    parser.add_argument("--revision", required=True, help="Source revision of this build, saved in receipts")
    parser.add_argument("--out", type=Path, required=True, help="Output directory in an existing parent")
    parser.add_argument("--resume", action="store_true",
                        help="Resume an interrupted output with the same inputs and parameters")
    parser.add_argument("--mode", choices=("static", "affinity", "both"), default="static")
    parser.add_argument("--static-repeat", action="store_true",
                        help="Also search the same static receptor twice per seed (two-state configurations)")
    parser.add_argument("--cross-seed-affinity", action="store_true",
                        help="Report equal-prior affinity across two states and two disjoint seed groups")
    parser.add_argument("--state-contrast-weight", type=float, metavar="W",
                        help="Report equal-prior affinity with a fixed state-contrast weight W in [0, 1]")
    parser.add_argument("--reference-run", type=Path, help="Completed matched affinity run of a same-assay reference")
    parser.add_argument("--reference-bound-state-prior", nargs="+", type=float, metavar="P",
                        help="Reference-bound state weights in configured state order (default: equal)")
    parser.add_argument("--reference-activity-nm", type=float, metavar="NM",
                        help="Optional positive reference measurement in nM from the same assay")
    parser.add_argument("--workers", type=int, default=1, help="Concurrent single-CPU searches")
    parser.add_argument("--timeout", type=int, default=240, help="Seconds allowed for each search")
    args = parser.parse_args()
    if min(args.workers, args.timeout) < 1:
        parser.error("--workers and --timeout must be positive")
    try:
        config = load_config(args.config.resolve(strict=True), args.mode, args.static_repeat)
        ok = run(config, args.vina.resolve(strict=True), args.revision, args.out, args.mode,
                 args.static_repeat, args.workers, args.timeout, cross_seed_affinity=args.cross_seed_affinity,
                 state_contrast_weight=args.state_contrast_weight, reference_run=args.reference_run,
                 reference_bound_state_prior=args.reference_bound_state_prior,
                 reference_activity_nm=args.reference_activity_nm, resume=args.resume)
    except (OSError, ValueError, TypeError, KeyError) as error:
        parser.error(str(error))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
