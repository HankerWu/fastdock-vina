# Direct use of the persistent scout in differential proposals

In the frozen eight reciprocal KEAP1 cases, 35 differential proposals reached ≤2 Å heavy-atom RMSD after local optimization. Nine read the scout as an immediate donor. In the other 26 the three donors all came from other slots. Across all 3,499 differential proposals, 1,531 read the scout. Four of 24 trajectories reached 2 Å at least once. Two first reached it with the scout as the negative operand and two without immediate scout access. Twenty trajectories contributed no hits; one worker contributed 20 of the 35 near differential proposals. The separate 512 local scout proposals gave one near hit, and the 192 initialization proposals gave zero. These are already-disclosed trajectories; the statistical unit for a hit is a proposal, and repeat hits can occur within a single worker and geometric region.

| Immediate scout role | All DE proposals | Near hunts | Near, accepted | Near, sent to second optimization |
|---|---:|---:|---:|---:|
| Base | 511 | 1 | 0 | 0 |
| Positive difference operand | 477 | 4 | 0 | 0 |
| Negative difference operand | 543 | 4 | 3 | 2 |
| Absent | 1,968 | 26 | 14 | 8 |

Direct scout access can coincide with discovery, and 26 hits establish that immediate access was unnecessary for those recorded moves. Those moves can still carry earlier geometric ancestry from the scout. Comparing the observed rates cannot estimate what would have happened on the same trajectory had the donor been replaced. A paired counterfactual intervention with a matched absolute proposal or controlled donor replacement remains open.

The observer reads the three existing indices after their native selection, before the base coordinates are copied. All eight published PDBQT pools matched native bytes, all three E/G totals matched the original raw logs in each cell, and the full 4,203 chronological post-hunt energies, coordinates at 17-digit precision and accept/save events matched the prior trace byte-for-byte. The compressed logs in raw/ contain the donor and native counter lines. The replay receipt hashes those logs, probe records, native pool and uncompressed original trace. Workers and worker_categories retain all zero-hit workers and categories. The read-only probe measures search identity; its runtime does not enter native efficiency estimates.

Run from the repository root with the same toolchain as persistent_scout. SOURCE is an exact scout source checkout, OBJECTS its native object directory and BOOST the Boost prefix. Use fresh work and build directories.

```sh
D=benchmarks/persistent_scout/donors
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python "$D/census.py"
python "$D/observe.py" "$SOURCE" "$OBJECTS" "$BOOST" "$WORK/bin"
python benchmarks/exploration_allocation/trace_run.py de "$WORK/bin/vina" "$WORK/w0" "$WORK/output/initial"
python benchmarks/exploration_allocation/trace_run.py de "$WORK/bin/vina" "$WORK/w1" "$WORK/output/extended" --extension
python "$D/census.py" --collect "$WORK/output" --output "$WORK/derived"
diff "$D/counts.csv" "$WORK/derived/counts.csv"
diff "$D/worker_categories.csv" "$WORK/derived/worker_categories.csv"
```
