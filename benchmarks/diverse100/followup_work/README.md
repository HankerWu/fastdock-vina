# Joint objective/gradient evaluation counts for the follow-up panels

This supplement joins the native receipts from four experiments to their three disjoint quasi-Newton stage counts. Every work.csv row identifies one task, source, exact ELF, original input/protocol/option-derived cache key, seed and published coordinate pool. The total adds hunt, second local refinement, and final explicit refinement. A stage count is an objective-and-gradient evaluation; it is not a separate count of energy-only work. Native CPU times stay attached to native performance. Observer CPU, wall time and peak RSS are charged separately in certification.csv.

|Panel|Native jobs|Engine-logged jobs|Official and parent observer jobs|
|---|---:|---:|---:|
|SLC5A2 ligand/receiver and rigid water|88|72|16|
|FOLH1 Ki at binuclear Zn|242|198|44|
|BRD4 BD2 Ki|264|216|48|
|CA2 neutron-supported controls|88|72|16|
|Total|682|558|124|

All 124 observer pools matched their stock pose SHA-256. The 682 native runs account for 18,757,048 joint evaluations: 3,209,151 in SLC5A2, 5,908,565 in FOLH1, 6,441,501 in BRD4 BD2 and 3,197,831 in CA2. The extra observer replays cost 118.580058 CPU seconds.

The source registry and frozen manifest define the complete cartesian product per cohort. Original native logs are parsed independently and all three totals must match the native receipt. Each official/parent observer uses the source-matched, authenticated instrumented ELF and the original input paths' content, CLI options, explicit seed and timeout. A successful exit, exactly one count per trajectory for each search stage, one final count, and byte-for-byte equality of all published coordinates and scores certify the observer result. Uncertified observations cannot contribute to work totals. The observer archive retains each log and receipt, and the output pose if it differs. The original stock coordinate pools, logs and receipts remain in the associated panel archives.

```bash
D=benchmarks/diverse100/followup_work
python "$D/certify.py" /tmp/fastdock-followup-verify --verify
python "$D/certify.py" /tmp/fastdock-followup-native --build "$OBSERVER_BUILD"
```

The first command requires no executable build. It independently restores the underlying native inputs, outputs and observer receipts, checks source identities and hashes, rescans logs and reproduces the cell, certification and cohort/engine tables byte for byte. The second launches or reuses all 124 upstream observer replays; build the authenticated counters using benchmarks/transition_validation/counters/build.sh. The expected two ELF hashes are in that directory's binaries.json. The two commands use independent work locations.
