# Independent held-out work certification

All 252 executed pools have certified counts of joint energy-and-gradient evaluations during hunt, the second minimization, and explicit receptor refinement. The 168 structural runs cover 2 primary SIGMAR1, 18 topology-sensitivity SIGMAR1 and 8 WDR5 cells for each of six real sources. The 84 affinity runs include all seven prepared WDR5 graphs and both seeds for six sources. Structural preparation exclusions retain their original denominators in each panel's planned.csv and have no docking evaluations. Counts do not include ordinary energy-only score calls or represent chemical preparation time.

For 140 builds/runs already exposing native counters, the check rereads the released native logs. For 84 official/parent runs it certifies the historical read-only observer ELF for the corresponding upstream source. For 28 additional affinity runs it replays the same previous differential or scheduled-restart executable with the native counters flag enabled. It checks every native PDBQT against its recorded digest and every replay against the entire native output byte stream. The observer-stage parser enforces exactly two trajectory counts per stage for affinity, three for structure, and one process-wide explicit refinement count. The native and telemetry ELF digests, input commands and per-run counts are in [cells.csv](cells.csv) and [raw.tar.xz](raw.tar.xz).

|Held-out arm|Cells per source|Official/parent hunt, save, explicit|Adaptive hunt, save, explicit|
|---|---:|---:|---:|
|SIGMAR1 primary|2|57,520 / 14,650 / 646|68,400 / 3,845 / 362|
|SIGMAR1 topology sensitivity|18|503,098 / 146,178 / 7,215|612,214 / 37,642 / 3,548|
|WDR5 structure|8|259,029 / 29,684 / 3,600|275,661 / 13,384 / 2,116|
|WDR5 affinity, all prepared graphs|14|300,293 / 36,315 / 5,570|322,009 / 14,877 / 3,715|

The 112 additional telemetry processes used 73.769 CPU seconds and 75.451 summed wall seconds, with a maximum single-process peak of 578,392 KiB. Native times remain in the respective structural and assay tables. The repeated pools are diagnostic work; they contribute no additional independent outcomes. [All six sources](summary.csv)

From the repository root, run `python benchmarks/allocation_transfer/counts/replay.py check`. A full replay can start from the archived native commands, prepared structures and assay files without prior working directories. Build the two passive upstreams per [the upstream observer build](../../transition_validation/counters/build.sh), use the original DE and blind executable identities in cells.csv, and run:

~~~sh
D=benchmarks/allocation_transfer/counts
python "$D/replay.py" replay "$PASSIVE" "$DE_VINA" "$BLIND_VINA" "$EMPTY_WORK" "$NEW_OUT"
cmp "$D/summary.csv" "$NEW_OUT/summary.csv"
~~~
