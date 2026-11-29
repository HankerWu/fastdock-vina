"""Offline scientific merge of frozen local jobs and GitHub Actions native shard artifacts."""

import argparse
import gzip
import io
import itertools
import json
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
EXT = HERE.parent
BASE = EXT.parent
REPO = BASE.parents[1]
sys.path[:0] = [str(EXT), str(BASE)]
import archive_runs
import checkpoint
import replay
import run
from hosted import FIXTURE, PROFILES, SHARDS, TIMEOUT
from overview import MEASURES, intervals, weighted

ENGINES = PROFILES.split(",")
CLOCKS = ("cpu_s", "wall_s", "peak_rss_kib")
KEY = ["seed", "engine", "task_id"]
PAIR_CONTROLS = [
    ("stable", "official"),
    ("blind", "de"),
    ("de", "stable"),
    ("scout", "blind"),
    ("bfgs", "bfgs_pre"),
]


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def read(path):
    return json.loads(path.read_bytes())


def write(data, path, columns=None):
    pd.DataFrame(data, columns=columns).to_csv(
        path, index=False, compression={"method": "gzip", "mtime": 0}
    )


def recipes(local, data):
    lockfile = BASE / "panel/lock.json"
    lock = read(lockfile)
    tasks = {t["task_id"]: t for t in run.rows(BASE / "panel/tasks.csv")}
    require(
        run.input_inventory(tasks.values(), data) == lock["inputs"]
        and run.sha(BASE / "panel/tasks.csv") == lock["manifest_sha256"]
        and run.sha(BASE / "METRICS.md") == lock["metrics_sha256"]
        and run.sha(BASE / "PROTOCOL.md") == lock["protocol_sha256"],
        "Panel/input freeze changed",
    )
    profiles = {r["engine"]: r for r in run.rows(BASE / "engine_lock.csv")}
    plan = []
    for h in checkpoint.PLAN_HASHES:
        path = local / f"plan-{h[:16]}.json"
        require(run.sha(path) == h, "Incorrect registered native schedule")
        plan.extend(read(path))
    expected = {}
    freeze = run.sha(lockfile)
    protocol = run.digest(run.encode([lock["metrics_sha256"], lock["protocol_sha256"]]))
    for task, engine, seed, regime, extra in plan:
        t = tasks[task]
        spec = profiles[engine]
        require(
            regime == "native" and not extra, "Non-native recipe in hosted schedule"
        )
        options = ["--cpu", "1", "--seed", str(seed)]
        for k in ("center_x", "center_y", "center_z", "size_x", "size_y", "size_z"):
            options.extend(["--" + k, str(t[k])])
        options.extend(spec["flags"].split())
        if engine not in ("official", "parent"):
            options.append("--search_counters")
        signed = dict(
            task_id=task,
            engine=engine,
            seed=seed,
            regime=regime,
            source_commit=spec["commit"],
            elf_sha256=spec["elf_sha256"],
            options=options,
            timeout_s=TIMEOUT,
            protocol_sha256=protocol,
            **{
                k + "_sha256": lock["inputs"][t[k]]
                for k in ("ligand", "reference", "receptor")
            },
        )
        key = run.digest(run.encode(signed))
        expected[key] = dict(**signed, key=key, original_freeze=freeze)
    require(len(expected) == 3542, "Wrong full schedule")
    return tasks, expected


def verified(root, expected):
    """Archive restoration checks blobs; also bind job, declared outcome and clocks to recipe."""
    result = {}
    for path in sorted(root.glob("jobs/*/*/receipt.json")):
        r = read(path)
        key = r["key"]
        require(
            key in expected and all(r.get(k) == v for k, v in expected[key].items()),
            f"Unregistered recipe {key}",
        )
        require(
            key not in result
            and path == root / "jobs" / key[:2] / key / "receipt.json",
            f"Invalid job location {path}",
        )
        for field, name in (("log", "native.log"), ("pose", "pose.pdbqt")):
            if r.get(field):
                require(
                    root / r[field] == path.parent / name,
                    f"Artifact path mismatch {key}",
                )
        require(
            r["log"]
            and run.verify_cache(root, r)
            and all(pd.notna(r[k]) and 0 <= r[k] < float("inf") for k in CLOCKS),
            f"Invalid clocks or artifacts {key}",
        )
        count = (root / r["pose"]).read_bytes().count(b"ENDMDL") if r["pose"] else 0
        status = (
            "timeout"
            if r["timed_out"]
            else "failed"
            if r["exit_code"]
            else "ok"
            if count
            else "empty"
        )
        require(
            count == r["published_n"] and status == r["status"],
            f"Native outcome mismatch {key}",
        )
        result[key] = r
    return result


def pinned_stock(sha, tmp, expected):
    """Read the stock cache used by this producing checkout, independently of later local work."""
    require(re.fullmatch("[0-9a-f]{40}", sha) is not None, "Invalid producing commit")
    git = ["git", "-C", str(REPO)]
    for path in (
        BASE / "panel/tasks.csv",
        BASE / "panel/lock.json",
        BASE / "engine_lock.csv",
        BASE / "METRICS.md",
        BASE / "PROTOCOL.md",
        EXT / "PROTOCOL.md",
    ):
        original = subprocess.check_output(
            [*git, "show", sha + ":" + str(path.relative_to(REPO))]
        )
        require(
            original == path.read_bytes(),
            f"Scientific freeze differs at producing commit: {path.name}",
        )
    # Read the exact producing checkout's binaries. Each signed recipe names one of these ELFs.
    prefix = str(HERE.relative_to(REPO))

    def git_blob(name):
        return subprocess.check_output([*git, "show", f"{sha}:{prefix}/{name}"])

    bundle = json.loads(git_blob("engines.json"))
    data = bytearray()
    for part in bundle["parts"]:
        require(Path(part["file"]).name == part["file"], "Invalid ELF bundle part")
        chunk = git_blob(part["file"])
        require(
            len(chunk) == part["size"] and run.digest(chunk) == part["sha256"],
            "ELF bundle part differs",
        )
        data.extend(chunk)
    require(run.digest(data) == bundle["archive_sha256"], "ELF bundle digest mismatch")
    elfs = {r["elf_sha256"] for r in expected.values()}
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:xz") as t:
        require(
            sorted(t.getnames()) == sorted(elfs | {"LICENSE"}),
            "Unexpected ELF inventory",
        )
        for h in elfs:
            binary = t.extractfile(h).read()
            require(
                binary.startswith(b"\x7fELF") and run.digest(binary) == h,
                "Registered binary digest mismatch",
            )
    paths = [
        str((BASE / "structural/raw/native").relative_to(REPO)),
        str((EXT / "raw").relative_to(REPO)),
    ]
    with tempfile.TemporaryDirectory(dir=tmp) as d:
        dest = Path(d)
        packed = subprocess.check_output([*git, "archive", sha, *paths])
        with tarfile.open(fileobj=io.BytesIO(packed)) as t:
            t.extractall(dest, filter="data")
        for p in paths:
            archive_runs.restore(dest / "stock", dest / p)
        records = verified(dest / "stock", expected)
    marker = str((HERE / "request.json").relative_to(REPO))
    marker = json.loads(subprocess.check_output([*git, "show", sha + ":" + marker]))
    return records, marker, bundle["archive_sha256"]


def host_labels(host, instance):
    machine = {
        k: v for k, v in host.items() if k not in ("run_id", "run_attempt", "commit")
    }
    cohort = host.get("provider", "local") + ":" + run.digest(run.encode(machine))[:20]
    return dict(instance=instance, cohort=cohort)


def artifact_directory(source, tmp):
    """Open the exact downloaded ZIP, unpacked artifact, or byte-verified split ZIP."""
    if source.is_dir():
        return source, None
    tmp.mkdir()
    if source.suffix == ".json":
        manifest = read(source)
        zipped = tmp / "artifact.zip"
        with zipped.open("wb") as dst:
            for part in manifest["parts"]:
                name = part["file"]
                require(Path(name).name == name, "Invalid ZIP part name")
                b = (source.parent / name).read_bytes()
                require(
                    len(b) == part["size"] and run.digest(b) == part["sha256"],
                    "Invalid ZIP part",
                )
                dst.write(b)
        require(run.sha(zipped) == manifest["archive_sha256"], "Invalid joined ZIP")
    else:
        zipped = source
    dest = tmp / "unzipped"
    dest.mkdir()
    with zipfile.ZipFile(zipped) as z:
        require(len(z.namelist()) == len(set(z.namelist())), "Duplicate ZIP members")
        for info in z.infolist():
            rel = Path(info.filename)
            require(not rel.is_absolute() and ".." not in rel.parts, "Invalid ZIP path")
            if not info.is_dir():
                path = dest / rel
                path.parent.mkdir(parents=True, exist_ok=True)
                with z.open(info) as src, path.open("wb") as out:
                    shutil.copyfileobj(src, out)
    return dest, run.sha(zipped)


def geometry(directory, frame, ids, blobs, data, out):
    """Use the unmodified receipt and its hash-verified coordinates at the original relative path."""
    directory.mkdir()
    index = directory / "runs.jsonl"
    with index.open("w") as stream:
        for i in ids:
            r = frame.at[i, "receipt"]
            print(json.dumps(r, sort_keys=True, separators=(",", ":")), file=stream)
            if r["pose"]:
                pose = directory / r["pose"]
                pose.parent.mkdir(parents=True, exist_ok=True)
                pose.symlink_to((blobs / r["pose_sha256"]).resolve())
    subprocess.run(
        [
            sys.executable,
            BASE / "check_pose_geometry.py",
            BASE / "panel/tasks.csv",
            data,
            index,
            out,
        ],
        check=True,
    )
    (out / "selected_receipts.jsonl.gz").write_bytes(
        gzip.compress(index.read_bytes(), mtime=0)
    )


def ingest(a, work, local, expected):
    # Run and attempt plus shard ID distinguish ephemeral VMs. Paths never supply scientific identities.
    batches = [("local", "matrix", a.local, local)]
    if a.local_retries:
        retry = verified(a.local_retries, expected)
        declared = set(
            re.findall(r"\b[0-9a-f]{64}\b", (EXT / "retries/PROTOCOL.md").read_text())
        )
        require(
            len(declared) == 3 and retry.keys() <= declared, "Unregistered local retry"
        )
        if a.require_complete:
            require(set(retry) == declared, "Missing a registered local retry")
        for key, rec in retry.items():
            require(
                key in local
                and local[key]["status"] != "ok"
                and rec["host"] == local[key]["host"],
                "Retry has no matching failed local first attempt",
            )
        batches.append(("local", "retry", a.local_retries, retry))
    checks = []
    memo = {}
    seen = set()
    positions = list(expected)
    for i, source in enumerate(a.artifacts):
        artifact, zip_sha = artifact_directory(source, work / f"input-{i}")
        smoke = read(artifact / "smoke.json")
        host = smoke["host"]
        shard = (
            read(artifact / "shard.json")
            if (artifact / "shard.json").is_file()
            else None
        )
        provider = host.get("provider")
        commit = host.get("commit", "")
        if provider == "github_actions":
            require(
                commit in a.hosted_commit
                and host.get("run_id", "").isdigit()
                and host.get("run_attempt", "").isdigit(),
                "Explicit --hosted-commit and Actions identity required",
            )
            if source.is_file() and source.suffix == ".json":
                packed = read(source)
                require(
                    packed.get("producing_sha", commit) == commit
                    and str(packed.get("run_id", host["run_id"])) == host["run_id"],
                    "Archive manifest/run identity mismatch",
                )
            if commit not in memo:
                memo[commit] = pinned_stock(commit, work, expected)
            stock, marker, bundle_hash = memo[commit]
            vm = f"actions:{host['run_id']}:{host['run_attempt']}:{shard['index'] if shard else 'control'}"
        else:
            require(
                provider == "local_smoke" and a.allow_local_diagnostic,
                "Local diagnostic needs explicit opt-in",
            )
            stock, marker, bundle_hash = local, {}, None
            vm = f"local-diagnostic:{i}"
        require(vm not in seen, "Duplicate artifact for the same run/attempt/VM")
        seen.add(vm)
        cache = work / f"smoke-{i}"
        archive_runs.restore(cache, artifact / "smoke_raw")
        controls = verified(cache, expected)
        declared = {row["key"]: row for row in smoke["rows"]}
        required = {
            k
            for k, r in expected.items()
            if r["task_id"] == FIXTURE and r["seed"] == run.PRIMARY_SEED
        }
        require(
            smoke["task"] == FIXTURE
            and smoke["seed"] == run.PRIMARY_SEED
            and declared.keys() == controls.keys() == required
            and len(smoke["rows"]) == 11,
            "Incomplete smoke panel",
        )
        passed = True
        for k, r in controls.items():
            d = declared[k]
            prior = stock[k]
            good = (
                r["status"] == prior["status"] == "ok"
                and r["pose_sha256"] == prior["pose_sha256"]
            )
            require(
                r["host"] == host
                and d["original"] == prior["pose_sha256"]
                and d["observed"] == r["pose_sha256"]
                and d["status"] == r["status"]
                and d["prior_key"] == k
                and d["passed"] == good
                and d["engine"] == r["engine"]
                and d["observed_cpu_s"] == r["cpu_s"],
                "Inconsistent smoke report",
            )
            passed &= good
        batches.append((vm, "smoke", cache, controls))
        kind = f"native-{shard['index']}" if shard else "smoke"
        archive_name = (
            f"diverse100-{kind}-{host['run_id']}-{host['run_attempt']}"
            if provider == "github_actions"
            else vm
        )
        meta = dict(
            instance=vm,
            provider=provider,
            commit=commit,
            request_marker=marker,
            verified_elf_bundle_sha256=bundle_hash,
            artifact=archive_name,
            zip_sha256=zip_sha,
            smoke_passed=passed,
            host=host,
        )
        if shard:
            idx = shard["index"]
            require(
                passed
                and shard["host"] == host
                and 0 <= idx < SHARDS
                and shard["shards"] == SHARDS,
                "Ineligible shard",
            )
            chunk = set(positions[idx::SHARDS])
            old = set(shard["existing"])
            added = set(shard["added"])
            require(
                len(old) == len(shard["existing"])
                and len(added) == len(shard["added"])
                and old == chunk & stock.keys()
                and added <= chunk - old
                and len(chunk) == shard["planned"]
                and shard["pending"] == len(chunk - old - added),
                "Shard allocation differs from producing checkout",
            )
            new = {}
            if (artifact / "delta").exists():
                cache = work / f"new-{i}"
                archive_runs.restore(cache, artifact / "delta")
                new = verified(cache, expected)
            require(
                new.keys() == added
                and Counter(r["status"] for r in new.values()) == shard["status"]
                and all(r["host"] == host for r in new.values()),
                "Shard archive differs from its claim",
            )
            if new:
                batches.append((vm, "matrix", cache, new))
            meta.update(
                index=idx,
                planned=len(chunk),
                existing=len(old),
                added=len(added),
                pending=shard["pending"],
            )
        else:
            require(
                not (artifact / "delta").exists(),
                "Delta present without shard inventory",
            )
        checks.append(meta)
    batches.sort(key=lambda v: (v[0] != "local", v[0], v[1]))
    checks.sort(key=lambda v: v["instance"])
    return batches, checks


def aggregate(frame):
    records = []
    for (seed, eng), g in frame.groupby(["seed", "engine"]):
        failed = g.status.ne("ok").astype(int)
        by_target = failed.groupby([g.family, g.target]).mean()
        rates = {
            "sample": failed.mean(),
            "target": by_target.mean(),
            "category": by_target.groupby(level=0).mean().mean(),
        }
        for row in weighted(g):
            row["failure_fraction"] = rates[row["weighting"]]
            for k in CLOCKS:
                row.pop(k, None)
            records.append(
                dict(seed=seed, engine=eng, failures=sum(g.status != "ok"), **row)
            )
    return records


def frontiers(attempts):
    rows = []
    # Every instance receives its own frontier. Pool only explicitly matching hardware/library/image cohorts.
    for dimension in ("instance", "cohort"):
        for (name, phase, seed), g in attempts.groupby([dimension, "phase", "seed"]):
            g = g.sort_values("instance").drop_duplicates(KEY)
            counts = g.groupby("task_id").engine.nunique()
            attempted = set(counts[counts == len(ENGINES)].index)
            complete = attempted - set(g.loc[g.status != "ok", "task_id"])
            matched = g[g.task_id.isin(complete)]
            if matched.empty:
                rows.append(
                    dict(
                        dimension=dimension,
                        host_pool=name,
                        phase=phase,
                        seed=seed,
                        common_attempted=len(attempted),
                        common_success=0,
                        common_targets=0,
                    )
                )
                continue
            t = (
                matched.groupby(["engine", "target"])[["top1_A", *CLOCKS]]
                .mean()
                .groupby("engine")
                .mean()
            )
            for e, row in t.iterrows():
                r = dict(
                    dimension=dimension,
                    host_pool=name,
                    phase=phase,
                    seed=seed,
                    engine=e,
                    common_attempted=len(attempted),
                    common_success=len(complete),
                    common_targets=matched.target.nunique(),
                    **row.to_dict(),
                )
                for cost in CLOCKS:
                    better = (
                        (t.top1_A <= row.top1_A)
                        & (t[cost] <= row[cost])
                        & ((t.top1_A < row.top1_A) | (t[cost] < row[cost]))
                    )
                    r[cost + "_pareto"] = not better.any()
                rows.append(r)
    return rows


def direction_rows(panel, cand, base, label, seed):
    cols = [k for k in MEASURES if k not in CLOCKS] + ["failed"]

    def slice_engine(e):
        sample = panel[panel.engine == e]
        return sample.assign(failed=sample.status.ne("ok").astype(int)).set_index(
            ["target", "task_id"]
        )[cols]

    a, b = slice_engine(cand), slice_engine(base)
    shared = a.index.intersection(b.index)
    deltas = a.loc[shared] - b.loc[shared]
    for metric in cols:
        d = deltas[metric].dropna()
        t = d.groupby(level="target").mean()
        lo, hi = intervals(t.to_numpy())
        for c, ref, mult in [(cand, base, 1), (base, cand, -1)]:
            yield dict(
                view=label,
                seed=seed,
                candidate=c,
                baseline=ref,
                metric=metric,
                paired_receipts=len(shared),
                valid_pairs=len(d),
                targets=len(t),
                candidate_lower=int((mult * d < 0).sum()),
                tied=int((d == 0).sum()),
                candidate_higher=int((mult * d > 0).sum()),
                mean_delta=mult * t.mean(),
                lo95=lo if mult == 1 else -hi,
                hi95=hi if mult == 1 else -lo,
            )


def paired_costs(frame):
    # Each side must come from the same machine or from the exact same software/hardware cohort.
    for level in ("instance", "cohort"):
        for (pool, seed), s in frame[frame.phase == "matrix"].groupby([level, "seed"]):
            panel = s.sort_values("instance").drop_duplicates(KEY)
            for cand, base in PAIR_CONTROLS:
                a = panel[panel.engine == cand].set_index(["target", "task_id"])
                b = panel[panel.engine == base].set_index(["target", "task_id"])
                common = a.index.intersection(b.index)
                complete = common[
                    a.loc[common].status.eq("ok") & b.loc[common].status.eq("ok")
                ]
                for cost in CLOCKS:
                    if not len(complete):
                        yield dict(
                            dimension=level,
                            host_pool=pool,
                            seed=seed,
                            candidate=cand,
                            baseline=base,
                            cost=cost,
                            paired_attempts=len(common),
                            paired_success=0,
                        )
                        continue
                    costs = pd.concat(
                        [a.loc[complete, cost], b.loc[complete, cost]], axis=1
                    )
                    costs.columns = ["candidate", "baseline"]
                    target = costs.groupby(level="target").mean()
                    means = target.mean()
                    lo, hi = intervals((target.candidate - target.baseline).to_numpy())
                    rlo, rhi = np.nan, np.nan
                    if len(target) > 1 and (target.baseline > 0).all():
                        rng = np.random.default_rng(20261129)
                        boot = target.to_numpy()[
                            rng.integers(0, len(target), (2000, len(target)))
                        ].mean(axis=1)
                        rlo, rhi = np.quantile(boot[:, 0] / boot[:, 1], [0.025, 0.975])
                    yield dict(
                        dimension=level,
                        host_pool=pool,
                        seed=seed,
                        candidate=cand,
                        baseline=base,
                        cost=cost,
                        paired_attempts=len(common),
                        paired_success=len(complete),
                        targets=len(target),
                        candidate_mean=means.candidate,
                        baseline_mean=means.baseline,
                        mean_delta=means.candidate - means.baseline,
                        lo95=lo,
                        hi95=hi,
                        ratio_of_means=means.candidate / means.baseline
                        if means.baseline
                        else None,
                        ratio_lo95=rlo,
                        ratio_hi95=rhi,
                    )


def main(a):
    a.out.mkdir(parents=True, exist_ok=False)
    tasks, expected = recipes(a.local, a.data)
    local = verified(a.local, expected)
    with tempfile.TemporaryDirectory(dir=a.out) as tmp:
        stock_dir = Path(tmp) / "released"
        for archive in (BASE / "structural/raw/native", EXT / "raw"):
            archive_runs.restore(stock_dir, archive)
        published = verified(stock_dir, expected)
        require(
            all(local.get(k) == v for k, v in published.items()),
            "Local input omitted or changed a released result/failure; restore both native archives first",
        )
        blobs = (a.out if a.keep_blobs else Path(tmp)) / "blobs"
        blobs.mkdir()
        batches, checks = ingest(a, Path(tmp), local, expected)
        attempts = []
        all_ranks = []
        indices = defaultdict(list)
        for vm, phase, root, records in batches:
            for key, r in records.items():
                for kind in ("pose", "log"):
                    if r[kind]:
                        dst = blobs / r[kind + "_sha256"]
                        if not dst.exists():
                            shutil.copyfile(root / r[kind], dst)
                cell, modes = replay.evaluate_row(
                    r, tasks[r["task_id"]], a.data, root, replay.mapped_rmsd
                )
                tags = host_labels(r["host"], vm)
                idx = len(attempts)
                attempts.append(
                    dict(
                        **cell,
                        **tags,
                        phase=phase,
                        attempt=idx,
                        key=key,
                        pose_sha256=r["pose_sha256"],
                        log_sha256=r["log_sha256"],
                        exit_code=r["exit_code"],
                        receipt=r,
                    )
                )
                all_ranks.extend(
                    dict(**m, **tags, phase=phase, attempt=idx) for m in modes
                )
                if phase == "matrix":
                    indices[key].append(idx)
        frame = pd.DataFrame(attempts)
        write(frame.drop(columns="receipt"), a.out / "attempts.csv.gz")
        write(all_ranks, a.out / "ranks.csv.gz")
        # Store original receipts and artifact locators. Raw evidence remains in the immutable inputs.

        with gzip.GzipFile(a.out / "receipts.jsonl.gz", "wb", mtime=0) as fh:
            for row in attempts:
                fields = {k: row[k] for k in ("instance", "phase", "receipt")}
                fh.write(
                    (
                        json.dumps(fields, sort_keys=True, separators=(",", ":")) + "\n"
                    ).encode()
                )
        (a.out / "artifacts.json").write_text(json.dumps(checks, indent=2) + "\n")
        selected = []
        consensus = []
        alternate = []
        inventory = []
        differences = []
        for key, recipe in expected.items():
            ids = indices[key]
            # Local is always first. Hosted-only ties use the documented run/attempt/VM priority.
            ids.sort(
                key=lambda i: (
                    attempts[i]["instance"] != "local",
                    attempts[i]["instance"],
                )
            )
            agree = (
                len({(attempts[i]["status"], attempts[i]["pose_sha256"]) for i in ids})
                <= 1
            )
            inventory.append(
                dict(
                    **{k: recipe[k] for k in ("task_id", "engine", "seed", "key")},
                    **{
                        k: tasks[recipe["task_id"]][k]
                        for k in ("family", "target", "task_type")
                    },
                    attempts=len(ids),
                    status=attempts[ids[0]]["status"] if ids else "pending",
                    primary_attempt=ids[0] if ids else None,
                    primary_instance=attempts[ids[0]]["instance"] if ids else "",
                    outcomes_agree=agree,
                )
            )
            if not ids:
                continue
            selected.append(ids[0])
            if agree:
                consensus.append(ids[0])
            alternate.append(
                next(
                    (
                        i
                        for i in ids[1:]
                        if (attempts[i]["status"], attempts[i]["pose_sha256"])
                        != (attempts[ids[0]]["status"], attempts[ids[0]]["pose_sha256"])
                    ),
                    ids[0],
                )
            )
            for i in ids[1:]:
                x, y = attempts[ids[0]], attempts[i]
                differences.append(
                    dict(
                        key=key,
                        task_id=x["task_id"],
                        engine=x["engine"],
                        seed=x["seed"],
                        primary_instance=x["instance"],
                        other_instance=y["instance"],
                        same_status=x["status"] == y["status"],
                        same_pose=x["pose_sha256"] == y["pose_sha256"],
                        primary_top1=x["top1_A"],
                        other_top1=y["top1_A"],
                        primary_oracle=x["oracle_A"],
                        other_oracle=y["oracle_A"],
                    )
                )
        write(inventory, a.out / "inventory.csv.gz")
        inventory_df = pd.DataFrame(inventory)
        denoms = (
            inventory_df.groupby(["seed", "engine", "family", "task_type", "status"])
            .size()
            .rename("cells")
            .reset_index()
        )
        write(denoms, a.out / "denominators.csv.gz")
        write(
            differences,
            a.out / "matrix_duplicates.csv.gz",
            [
                "key",
                "task_id",
                "engine",
                "seed",
                "primary_instance",
                "other_instance",
                "same_status",
                "same_pose",
                "primary_top1",
                "other_top1",
                "primary_oracle",
                "other_oracle",
            ],
        )
        if a.keep_selected_cache:
            cache = a.out / "stock"
            cache.mkdir()
            for h in checkpoint.PLAN_HASHES:
                plan = f"plan-{h[:16]}.json"
                shutil.copyfile(a.local / plan, cache / plan)
            for i in selected:
                r = attempts[i]["receipt"]
                job = cache / "jobs" / r["key"][:2] / r["key"]
                job.mkdir(parents=True)
                (job / "receipt.json").write_text(json.dumps(r, sort_keys=True) + "\n")
                for k in ("pose", "log"):
                    if r[k]:
                        (cache / r[k]).hardlink_to(blobs / r[k + "_sha256"])
            require(
                len(verified(cache, expected)) == len(selected),
                "Selected receipt export failed verification",
            )
        write(frontiers(frame), a.out / "host_frontiers.csv.gz")
        resource_rows = []
        for level in ("cohort", "instance"):
            for (name, phase, seed, engine), g in frame.groupby(
                [level, "phase", "seed", "engine"]
            ):
                resource_rows.append(
                    dict(
                        dimension=level,
                        host_pool=name,
                        phase=phase,
                        seed=seed,
                        engine=engine,
                        observations=len(g),
                        unique_cells=g.key.nunique(),
                        successes=int(g.status.eq("ok").sum()),
                        cpu_total_s=g.cpu_s.sum(),
                        mean_cpu_s=g.cpu_s.mean(),
                        wall_process_total_s=g.wall_s.sum(),
                        mean_wall_s=g.wall_s.mean(),
                        mean_peak_rss_kib=g.peak_rss_kib.mean(),
                        max_peak_rss_kib=g.peak_rss_kib.max(),
                    )
                )
        write(resource_rows, a.out / "host_usage.csv.gz")
        write(paired_costs(frame), a.out / "host_paired_costs.csv.gz")
        retry_rows = []
        for _, rec in frame[frame.phase.eq("retry")].iterrows():
            first = frame.loc[indices[rec.key][0]]
            retry_rows.append(
                dict(
                    key=rec.key,
                    engine=rec.engine,
                    seed=rec.seed,
                    task_id=rec.task_id,
                    first_status=first.status,
                    retry_status=rec.status,
                    first_attempt=first.attempt,
                    retry_attempt=rec.attempt,
                    first_cpu_s=first.cpu_s,
                    retry_cpu_s=rec.cpu_s,
                    first_wall_s=first.wall_s,
                    retry_wall_s=rec.wall_s,
                    first_peak_rss_kib=first.peak_rss_kib,
                    retry_peak_rss_kib=rec.peak_rss_kib,
                    retry_top1_A=rec.top1_A,
                    retry_best5_A=rec.best5_A,
                    retry_oracle_A=rec.oracle_A,
                    retry_pose_sha256=rec.pose_sha256,
                )
            )
        if retry_rows:
            write(retry_rows, a.out / "local_retries.csv.gz")
        summaries = []
        quantiles = []
        budget = []
        matched_budget = []
        seed_budget = []
        budgets_common_k = []
        nominal = pd.read_csv(BASE / "structural/results/cells.csv.gz")
        original_tasks = set(nominal.loc[nominal.regime.eq("native"), "task_id"])
        nominal = nominal[nominal.regime.eq("nominal")].copy()
        nominal[list(CLOCKS)] = np.nan
        nominal_ranks = pd.read_csv(BASE / "structural/results/ranks.csv.gz").query(
            "regime == 'nominal'"
        )
        paired = []
        common_k = []
        views = [("first_attempt", selected)]
        if len(consensus) != len(selected):
            views.extend(
                [
                    ("concordant_only", consensus),
                    ("first_discordant_alternative", alternate),
                ]
            )
        for label, ids in views:
            if ids:
                geometry(
                    Path(tmp) / ("geo-" + label),
                    frame,
                    ids,
                    blobs,
                    a.data,
                    a.out / ("geometry_" + label),
                )
            sub = frame.loc[ids].copy()
            if sub.empty:
                continue
            complete = sub.groupby(["seed", "task_id"]).engine.transform(
                "nunique"
            ) == len(ENGINES)
            for scope, sample in (
                ("observed", sub),
                ("all_engines_attempted", sub[complete]),
            ):
                for row in aggregate(sample):
                    summaries.append(dict(view=label, support=scope, **row))
            quantiles.extend(dict(view=label, **q) for q in replay.distributions(sub))
            science = sub.copy()
            science[list(CLOCKS)] = np.nan
            for row in replay.budget_effects(science, nominal, original_tasks):
                if row["metric"] not in CLOCKS:
                    budget.append(dict(view=label, **row))
            for row in replay.seed_budget_effects(science, nominal):
                if row["metric"] not in CLOCKS:
                    seed_budget.append(dict(view=label, **row))
            for row in replay.matched_summary(science, nominal):
                matched_budget.append(
                    dict(
                        view=label, **{k: v for k, v in row.items() if k not in CLOCKS}
                    )
                )
            for seed, panel in sub.groupby("seed"):
                for cand, base in itertools.combinations(ENGINES, 2):
                    if cand not in set(panel.engine) or base not in set(panel.engine):
                        continue
                    paired.extend(direction_rows(panel, cand, base, label, seed))
            # All-engine common K requires all 11 successful coordinate pools; retain zero K for failed complete cells.
            ranked = pd.DataFrame(all_ranks)
            if ranked.empty:
                continue
            selected_ranks = ranked[ranked.attempt.isin(ids)]
            for row in replay.equal_k(selected_ranks, nominal_ranks):
                budgets_common_k.append(dict(view=label, **row))
            ranks = selected_ranks.groupby(KEY).rmsd_A.apply(list).to_dict()
            for (seed, task), g in sub.groupby(["seed", "task_id"]):
                if len(g) != len(ENGINES):
                    continue
                k = min(len(ranks.get((seed, e, task), [])) for e in ENGINES)
                for e in ENGINES:
                    common_k.append(
                        dict(
                            view=label,
                            seed=seed,
                            task_id=task,
                            engine=e,
                            common_k=k,
                            best_A=min(ranks[seed, e, task][:k]) if k else None,
                        )
                    )
        write(quantiles, a.out / "quantiles.csv.gz")
        write(summaries, a.out / "accuracy_summary.csv.gz")
        write(paired, a.out / "paired.csv.gz")
        write(common_k, a.out / "all_engine_common_k.csv.gz")
        write(budget, a.out / "budget_effects.csv.gz")
        write(matched_budget, a.out / "matched_budget_summary.csv.gz")
        write(seed_budget, a.out / "seed_budget_effects.csv.gz")
        write(budgets_common_k, a.out / "budget_common_k.csv.gz")
        counts = Counter(row["status"] for row in inventory)
        result = dict(
            local_first_attempts=len(local),
            immutable_plan_sha256=list(checkpoint.PLAN_HASHES),
            source_registry_sha256=run.sha(BASE / "engine_lock.csv"),
            panel_lock_sha256=run.sha(BASE / "panel/lock.json"),
            planned=len(expected),
            observed=len(selected),
            status=counts,
            matrix_attempts=sum(map(len, indices.values())),
            duplicate_attempts=len(differences),
            conflicting_cells=len(selected) - len(consensus),
            smoke_attempts=int((frame.phase == "smoke").sum()),
            local_retry_attempts=len(retry_rows),
            github_artifacts=sum(c["provider"] == "github_actions" for c in checks),
        )
        full = defaultdict(list)
        for c in checks:
            if "index" in c and c["provider"] == "github_actions":
                full[(c["host"]["run_id"], c["host"]["run_attempt"])].append(c)
        result["shard_runs"] = [
            dict(
                run_id=k[0],
                run_attempt=k[1],
                shards=len(g),
                shard_indices=sorted(c["index"] for c in g),
                planned=sum(c["planned"] for c in g),
                existing=sum(c["existing"] for c in g),
                added=sum(c["added"] for c in g),
                pending=sum(c["pending"] for c in g),
            )
            for k, g in sorted(full.items())
        ]
        if a.require_complete:
            require(
                len(selected) == len(expected)
                and any(
                    v["shard_indices"] == list(range(SHARDS)) and not v["pending"]
                    for v in result["shard_runs"]
                ),
                "Complete 32-shard coverage required",
            )
        (a.out / "summary.json").write_text(json.dumps(result, indent=2) + "\n")
        print(json.dumps(result))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("local", "data", "out"):
        p.add_argument("--" + k, type=Path, required=True)
    p.add_argument(
        "--hosted-commit",
        action="append",
        default=[],
        help="Expected producing Git SHA, repeatable",
    )
    p.add_argument(
        "--allow-local-diagnostic",
        action="store_true",
        help="Accept an explicitly labelled local smoke",
    )
    p.add_argument("artifacts", type=Path, nargs="*")
    p.add_argument(
        "--local-retries",
        type=Path,
        help="Separate identical-recipe retries registered in retries/PROTOCOL.md",
    )
    p.add_argument(
        "--keep-blobs",
        action="store_true",
        help="Keep expanded deduplicated raw blobs in the report",
    )
    p.add_argument(
        "--keep-selected-cache",
        action="store_true",
        help="Export original selected receipts, logs and coordinates in stock/ for count observers",
    )
    p.add_argument(
        "--require-complete",
        action="store_true",
        help="Require all scheduled cells plus a complete 32-shard Actions run with zero pending",
    )
    args = p.parse_args()
    out = args.out.resolve()
    require(not out.exists(), "Choose a new report directory")
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as stage:
        args.out = Path(stage) / "verified"
        main(args)
        args.out.rename(out)
