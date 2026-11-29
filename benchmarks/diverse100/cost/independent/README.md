# Held-out calibration results

The three registered cases produced 12 warmups, 129 fitting launches, and 72 confirmation launches (213 total, 205.56 process CPU seconds). Unmodified source-locked binaries ran serially on guest logical CPU 8. The VM exposes neither the physical sibling topology through sysfs nor an exclusive reservation. The strict physical-core comparison is therefore 0/18. Seven pairs passed both numeric and coordinate checks. An accepted timing comparison under the original cohort's rule and a verified exclusive-physical-core comparison have separate columns.

|Comparator versus official|Planned and measured|Within median, repeat-spread and output gates|Strict exclusive-core pairs|
|---|---:|---:|---:|
|Original FastDock|6|2|0|
|Production|6|2|0|
|Original differential|6|3|0|

All eighteen decisions appear in [gates.csv](gates.csv), including multiple reasons per comparison. The previous independently fitted cohort is retained in [historical_gates.csv](historical_gates.csv), with zero of six for each comparator under its original gate. In the new cohort all 24 site/engine/seed triples reproduced the same coordinates across three independent launches. Fourteen of 18 median ratios passed; spread failures can overlap with ratio failures. The numeric columns in cells.csv describe guest-process diagnostics. Report strict decisions from gates.csv. The timing launch protocol uses uninstrumented CLIs, and separate observer work does not enter CPU estimates.

Run from the repository root with the locked ELF mapping and restored Diverse100 inputs. On an exclusive host the scheduler reservation JSON must include the boot ID digest, logical CPU number, thread_siblings_list matching the kernel, exclusive_physical_core=true and the actual scheduler grant. The reservation must cover every SMT sibling. Without that evidence omit the option to obtain the guest-core diagnostics.

~~~sh
D=benchmarks/diverse100
python "$D/cost/verify_trajectory.py" "$D/cost/independent" --independent --manifest "$D/panel/tasks.csv" --data "$DATA"
# New allocations on a new host. Use an empty WORK and its real reservation.
for stage in fit confirm; do
  python "$D/cost/independent/run.py" "$stage" --core "$CORE" --reservation "$RESERVATION" --work "$WORK" --bins "$BINS" --data "$DATA"
done
python "$D/cost/independent/run.py" report --work "$WORK"
~~~
