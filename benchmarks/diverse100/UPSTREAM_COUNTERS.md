# Passive upstream evaluation counts

AutoDock Vina 1.2.7 and the original FastDock binary do not print stage counters. The existing audited observers for the same official and parent source identities apply the project's passive instrumentation to each real codebase. The build procedure and pinned ELF digests are under `benchmarks/transition_validation/counters/`. The context adjustment for the FastDock parent is in `benchmarks/cumulative/affinity/instrument.py`. The patch increments no search or RNG state.

Run after launching native nominal jobs, from the repository root:

```sh
python benchmarks/diverse100/upstream_telemetry.py \
  --manifest benchmarks/diverse100/panel/tasks.csv --stock RUNS --data PREPARED \
  --build OBSERVER_BIN_ROOT --cache TELEMETRY_CACHE \
  --out benchmarks/diverse100/upstream_counters --workers 3
```

The observer uses the stock task's verified inputs, command options, explicit seed and one CPU. Each primary nominal record must reproduce the exact public pose-pool SHA-256 and contain three hunt counts, three second-refinement counts, and one final explicit-refinement count. Only then are stage counts marked certified. The underlying stock pool already contains every matched output byte. Mismatches retain their observer pose; missing or failed native jobs remain identifiable. Every observer log is preserved in a compact archive. Re-running verifies the per-job observer receipt and uses existing logs, rebuilding the aggregate on newly completed stock jobs.

Counts are joint objective-and-gradient evaluations in the instrumented quasi-Newton calls. The three disjoint stages may be summed. They do not measure separate energy-only evaluations, the cost of grid construction, evaluation semantics of other physical models, or all function calls in an entire process. CPU, wall time and peak RSS of the observer replay are separate from native benchmark performance.

For offline verification, run `python verify_upstream_counts.py upstream_counters RUNS` with the stock receipts and original published pose objects expanded. The checker independently sums each of the three stage fields from the archived observer logs and verifies the stock binary identity and the pose, log and receipt hashes. It rejects published counts from uncertified rows.

The same runner accepts `--regime native --seed 410017 --category-sample` for native-default controls and `--regime nominal --seed 410029 --category-sample` for the alternate seed. Use separate result and cache directories to preserve the primary certificates. The category sample uses the preregistered minimum SHA-256 task ID from each class. On the upstream 1.2.7 CLI, absence of an explicit exhaustiveness option means eight trajectories. The verifier reads the original stock options and requires eight hunt and eight second-stage log entries for defaults, or three of each for the nominated nominal budget. Each run includes one explicit-refinement telemetry record.
