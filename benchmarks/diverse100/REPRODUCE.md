# Reproducing the 100-target experiment

续试从[原生默认缓存和两份冻结计划](native_extension/README.md)恢复。[跨宿主原始 ZIP、收据验证与结构汇总](native_extension/hosted/MERGE.md)以及[上游计数认证](native_extension/hosted_counters/README.md)分别处理不同机器的记录。[续试各独立数据集](CONTINUATION.md)附原生和离线重放入口。

Run from benchmarks/diverse100 in a checkout with Git history. Use Python 3.12, NumPy, SciPy, pandas and matplotlib for numerical analysis. The chemistry replay uses the RDKit, Meeko, and Gemmi versions in DATA.md. Set OMP_NUM_THREADS=1 and OPENBLAS_NUM_THREADS=1. Native builds use Linux, a supported C++ compiler and compiled Boost libraries. The exact compiler and build provenance are in builds/. Inputs and cached results can be restored without fetching upstream data.

A single command verifies the distributed inputs and coordinate pools, recomputes all ten structural tables, and compares them to the published data. Run `python reproduce_results.py /tmp/diverse100-replay`. To also relaunch all 11 source profiles on one registered task, add `--bins /path/to/binaries.json`. The chemistry imports used by the shared RMSD module require RDKit for the structural replay. In an independent checkout of result commit 0fa8084c04eb338ea1afb11b5480f98c003bd6f3, the command restored 672 input files, verified all 3,674 native receipts and their coordinates and logs, reran one original job per profile, and reproduced all ten published numeric tables byte for byte after decompression.

## Recover the prepared panel and the registered measurements

~~~sh
python restore_panel.py /tmp/diverse100-data
python archive_runs.py restore /tmp/diverse100-runs structural/raw/nominal
python archive_runs.py restore /tmp/diverse100-runs structural/raw/native
python run.py export --out /tmp/diverse100-runs
python verify_panel.py /tmp/diverse100-runs /tmp/diverse100-data
python evaluate_poses.py panel/tasks.csv /tmp/diverse100-runs/runs.jsonl /tmp/diverse100-eval --data /tmp/diverse100-data --raw /tmp/diverse100-runs
python overview.py /tmp/diverse100-eval/cells.csv panel/tasks.csv release/complexes.csv /tmp/diverse100-overview
python affinity/replay_new.py --verify
~~~

panel/tasks.csv is the 310-task entry point. release/tasks.csv is the 304-task holo core. panel/lock.json pins every structural ligand, receptor and reference. Raw diffraction/cryo-EM deposits, PDB coordinate files and Chemical Component Dictionary sources are linked in DATA.md, release/sources.csv and deposit_validation.csv. The 8.4 MB compressed holo prepared cache avoids drift when provider coordinates or the chemistry toolchain change. The apo extension has separate admitted-source records and residue transforms. The original historical regression data remain under ../cumulative and the original experimental directories.

## Execute a new native comparison

~~~sh
python build_versions.py /tmp/diverse100-build --boost /path/to/boost --jobs 4
python verify_panel.py /tmp/diverse100-runs /tmp/diverse100-data --bins /tmp/diverse100-build/binaries.json
~~~

The native replay verifies the distributed ELF hashes. A distinct build toolchain may produce a different ELF. The builder records that identity in its own engine_lock.csv. Use --versions with that file for a separately identified run. Each profile binds a real commit, executable and mode-specific CLI flags.

~~~sh
args=(--manifest panel/tasks.csv --lock panel/lock.json --data /tmp/diverse100-data --bins /tmp/diverse100-build/binaries.json --versions /tmp/diverse100-build/engine_lock.csv --out /tmp/diverse100-runs --engine official,parent,stable,de,blind,scout,early,smooth,smooth_off,bfgs_pre,bfgs)
python run.py run "${args[@]}" --regime nominal --jobs 6
python run.py run "${args[@]}" --regime nominal --repeat --jobs 6
python run.py run "${args[@]}" --regime native --jobs 6
~~~

Running the same command again verifies and reuses the native logs and coordinate pools already present. Each key covers source, ELF, task, receptor, ligand, reference graph/coordinates, CLI options, seed, timeout and protocol identity. A release extension with identical cases and these same identities can reuse their receipts. Interrupted jobs have no final receipt and are reissued. Named runs with process failures, empty pools and timeouts retain exit status and logs. To deliberately rerun such an attempt, specify a separate output directory so the original failure remains available. On a shared filesystem workers can take disjoint --shard-index values for the same --shards count. Jobs lock, run in a temporary directory and atomically publish a receipt.

The native-default and seed-repeat schedules contain one preselected task per functional category. The primary nominal schedule covers all 310 tasks. For the independently calibrated budgets and all pass/fail decisions see NEW_COST_PROTOCOL.md and cost/. Recompute historical regression results with python ../landscape_reconstruction/verify.py from this directory. Check the cumulative ledger from the repository root with python benchmarks/cumulative/ledger.py.

A separately registered continuation can apply native defaults to the entire 310-task manifest with `--regime native --full-native`. Use a new result directory and restore the published cache there first. The 12 previously measured tasks retain their same native job keys. The extension is not part of the current 132-run default cohort.
