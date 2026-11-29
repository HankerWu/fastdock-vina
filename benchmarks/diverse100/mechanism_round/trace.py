"""Capture native snapshots and base MT19937 words, replay a common tape and cross-solve each proposal."""

import argparse
from contextlib import contextmanager
import json
import os
from pathlib import Path
from fixed_pools import ARMS, BASE, CASES, locked_files, run


@contextmanager
def settings(**config):
    names = ("FD_BFGS_TRACE", "FD_BFGS_SHADOW", "FD_TAPE_RECORD", "FD_TAPE_REPLAY")
    original = {k: os.environ.get(k) for k in names}
    try:
        for k in names:
            if k in config:
                os.environ[k] = str(config[k])
            else:
                os.environ.pop(k, None)
        yield
    finally:
        for k, v in original.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v


def execute(root, path, cmd, receipts, **config):
    path.mkdir(parents=True)
    with settings(**config):
        stats = run.native(cmd, path, 240)
    stats.update(
        command=list(map(str, cmd)),
        environment={k: str(v) for k, v in config.items()},
        directory=str(path.relative_to(root)),
        binary_sha256=run.sha(Path(cmd[0])),
        log_sha256=run.sha(path / "native.log"),
    )
    receipts.append(stats)
    (root / "receipts.json").write_text(json.dumps(receipts, indent=2) + "\n")
    if stats["exit_code"]:
        raise RuntimeError(str(path / "native.log"))


def main(a):
    results = a.out.resolve()
    results.mkdir(parents=True)
    jobs = {
        (j["task_id"], j["engine"]): j
        for j in run.rows(a.jobs / "runs.jsonl")
        if j["seed"] == 410017 and j["regime"] == "nominal"
    }
    tasks = {t["task_id"]: t for t in run.rows(BASE / "panel/tasks.csv")}
    costs = []
    for case in CASES:
        task, site = tasks[case], results / case
        prepared = [
            "--ligand",
            (a.data / task["ligand"]).resolve(),
            "--receptor",
            (a.data / task["receptor"]).resolve(),
        ]
        commands = {}
        for arm in ARMS:
            job = jobs[case, arm]
            locked_files(task, a.data, job, a.jobs)
            cmd = [
                (a.bins / arm / "vina").resolve(),
                *prepared,
                *job["options"],
                "--out",
                "pose.pdbqt",
            ]
            commands[arm] = cmd
            local = site / arm
            tape = local / "words"
            tape.mkdir(parents=True)
            trace = local / "path.tsv"
            execute(
                results,
                local / "record",
                cmd,
                costs,
                FD_BFGS_TRACE=trace,
                FD_TAPE_RECORD=tape,
            )
            if run.sha(local / "record/pose.pdbqt") != job["pose_sha256"]:
                raise RuntimeError(
                    f"{case} {arm} native pool changed under observation"
                )
            proposals = [
                line.split("\t")[3]
                for line in trace.read_text().splitlines()
                if line.startswith("P\t")
            ]
            (local / "proposals").write_text("\n".join(proposals) + "\n")
        united = site / "common_words"
        united.mkdir()
        streams = [{p.name for p in (site / arm / "words").iterdir()} for arm in ARMS]
        if len(streams[0]) != 4 or streams[0] != streams[1]:
            raise ValueError(
                f"Missing worker or master RNG stream in {case}: {streams}"
            )
        for seed in sorted(streams[0]):
            x, y = sorted(
                [(site / arm / "words" / seed).read_bytes() for arm in ARMS], key=len
            )
            if not y.startswith(x):
                raise ValueError(f"Disagreeing native MT words: {case} {seed}")
            (united / seed).write_bytes(y)
        for arm in ARMS:
            local = site / arm
            replay = local / "replay.tsv"
            execute(
                results,
                local / "replay",
                commands[arm],
                costs,
                FD_BFGS_TRACE=replay,
                FD_TAPE_REPLAY=united,
            )
            if (
                replay.read_bytes() != (local / "path.tsv").read_bytes()
                or run.sha(local / "replay/pose.pdbqt")
                != jobs[case, arm]["pose_sha256"]
            ):
                raise ValueError(
                    f"Common tape changed native trace or published pool: {case} {arm}"
                )
            for solver in ARMS:
                execute(
                    results,
                    local / ("shadow-" + solver),
                    commands[solver],
                    costs,
                    FD_BFGS_TRACE=local / (solver + ".shadow"),
                    FD_BFGS_SHADOW=local / "proposals",
                )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("out", "data", "jobs", "bins"):
        p.add_argument("--" + key, type=Path, required=True)
    main(p.parse_args())
