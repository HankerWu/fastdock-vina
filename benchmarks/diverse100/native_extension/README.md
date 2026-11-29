# Native-default continuation

This directory extends the completed low-budget experiment. The pinned 310-task schedule at native defaults and the 12-task second seed give 3,542 distinct jobs across 11 profiles. The baseline archive supplies 132 native receipts. This directory supplies only the added receipts; restore both archives into the same cache. See PROTOCOL.md for the frozen hypotheses and eligibility.

Use commands below from benchmarks/diverse100. Set BINS to the JSON map of the verified engine executables. DATA, RUNS, OUT and SNAP are fresh writable paths. Use the build_versions.py and restore_panel.py commands in ../REPRODUCE.md. A fresh compilation with a different ELF hash defines a new experiment.

~~~bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python restore_panel.py "$DATA"
python archive_runs.py restore "$RUNS" structural/raw/native
python archive_runs.py restore "$RUNS" native_extension/raw
python native_extension/replay.py "$RUNS" "$DATA" "$OUT"
python run.py export --out "$RUNS"
python check_pose_geometry.py panel/tasks.csv "$DATA" "$RUNS/runs.jsonl" "$OUT/geometry"

args=(--manifest panel/tasks.csv --lock panel/lock.json --versions engine_lock.csv
      --data "$DATA" --bins "$BINS" --out "$RUNS"
      --engine official,parent,stable,de,blind,scout,early,smooth,smooth_off,bfgs_pre,bfgs)
python run.py run "${args[@]}" --regime native --full-native --jobs 4
python run.py run "${args[@]}" --regime native --repeat --jobs 2

python native_extension/checkpoint.py "$RUNS" "$DATA" "$SNAP"
~~~

An optional parallel worker can consume a subset of the registered schedule (e.g. `--engine de --regime native --repeat --jobs 1`). It uses the same locking and options as the full schedule. The two frozen plan hashes are validated on checkpoint. Each completed immutable receipt is linked once into a snapshot, verified against the frozen manifest and native artifacts, then archived. The checkpoint excludes the 132 unchanged historical receipts. Never merge a live directory containing nominal runs into this native-only replay.

The inventory identifies all 3,542 registered cells, including pending jobs; filenames and E/G, clocks, status and raw coordinates are in the restored receipts. Unexecuted cells are distinct from failed process exits, empty pools and timeouts. Cases executed first may differ in difficulty or version membership from the full schedule. Source-stage counter fields record joint objective/gradient calls. Original upstream native subpanel counts use the stock-coordinate-matched historical observer certificates. Other absent counters are unavailable; detailed CPU/wall/RSS come from the measured native stock launches.

Cell and rank tables retain every available RMSD and energy. The paired table uses same-task paired differences and a 2,000-draw target-cluster interval. Pairing is performed before calculating per-target means. Rows include native–nominal budget pairs, comparisons between native engines, and native second–primary seed comparisons. The common-K table truncates the two native/nominal mode lists to their shared length before finding the best pose in each. The summary describes observed support and the subset with receipts from all eleven native engines. Quantiles use inverse ECDFs with equal task, target, or category weight on valid poses. Failures remain misses for hit rates. Frontiers include both budgets for all eleven engines on precisely the same completed tasks and seed; processing times are observed, without equal-cost qualification. The geometry tables use the same graph, chirality and clash screens as the original study. Acceptance as an exclusive-core equal-cost comparison requires the separate cost protocol.

budget_effects.csv.gz computes the change in native versus nominal candidate-minus-baseline differences on identical task/seed quadruplets. It gives target-equal native and nominal differences, the interaction and target-bootstrap intervals. The original 12 and other 298 tasks have separate rows when measurements exist. Native CPU ratios divide the two target-equal means and bootstrap the same target sample for both engines; these descriptive ratios are independent of the equal-cost calibration.

To include a new-seed native binary replay in the numerical reconstruction, append `--bins "$BINS" --native-key 5bdf214c2a2deabcdf7093cdc7218709bbfa26f9755713849edac1e087ab9982` to native_extension/replay.py. This selects the CYP3A4 8SO1 DE job on the registered second seed. The script verifies the original ELF, reruns the exact input and options and requires byte-identical coordinates.

seed_budget_effects.csv.gz restricts each engine to task IDs present at both budgets on both seeds. It reports each of the four target-equal means and the difference between the seed-specific native-minus-nominal changes, with a paired target-bootstrap interval. Each row discloses its support while the repeat schedule is in progress.

`python native_extension/plot.py "$OUT"` reproduces the primary common-support frontier figure. Each line joins the two measured budgets for one executable/profile. The dashed line connects the observed nondominated configurations.

The cross-budget contrast varies all options that differ between the nominal and native-default protocols. For example, the nominal run specified an evaluation cap and a 100 kcal/mol publication window; a native run inherits its program defaults. A paired difference estimates this joint protocol effect. Equal K controls the length of the examined returned prefix. Local search trajectories and publication-window censoring still require separate controls for causal attribution.

matched_budget_summary.csv.gz reports absolute values at both budgets on identical per-profile task and seed supports, for all cases and within each functional category. Its sample-, target- and category-equal means distinguish whole-panel effects from changes driven by uneven task multiplicity.

The early independent-seed snapshot includes four additional stock-matched upstream observer re-executions (official and parent on ITK and BCL2L1). `python verify_upstream_counts.py native_extension/counters_repeat "$RUNS"` re-sums each archived log, checks the source and observer binary fingerprints, confirms eight hunt/second-stage entries and one explicit stage and verifies that the observer reproduced the entire stock pose pool. Its 20 waiting entries were pending in that observer snapshot. The native inventory is the source of completed native-job counts. Individual observer CPU/wall/RSS are separate from the measured stock cost.

In the latest inventory, `original_split` preserves the original release assignment. The cell's `split` has the same historical meaning. `current_exposure=revealed_diverse100` explicitly marks all 310 scheduled tasks, including the original nine tentative holdout targets, as already observed in this continuation.

failures.csv.gz records every failed, empty or timed-out attempt with its exit code, timeout flag, timing, receipt key and raw log/pose references. The common-support frontier drops a task for every engine if any of its eleven primary or repeat native cells lacks a valid pose. Its counts disclose all eleven-attempted tasks and excluded failures. The all-attempted summary and inventory preserve the original denominators. Interpret frontier values conditional on complete valid poses.

Use `--verify` with a fresh output directory on the exact published archive to compare the 12 recomputed numeric tables byte for byte after decompression. This can be combined with `--native-key` and `--bins`. An extended cache contains new observations; omit `--verify` when producing a new checkpoint.
