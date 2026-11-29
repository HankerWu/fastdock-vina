# Where the search paths diverge

Passive observation reproduced all 30 native coordinate pools on six nominal-budget tasks. Five engines contributed 29,049 proposals across 90 trajectories. Four SLC5A2 dry tasks form the newly opened validation family. HTR2B and PGR are previously exposed failure examples. The deposited structures define known sites. The population protocol was registered after the holdout team registered its own hypotheses and before this observer's runs, without access to SLC5A2 outcomes by the observer's author.

## Reaching, retaining and ranking near poses

| Cell | Engine | Pre-hunt near | After hunt near | Accepted near | After save near | Near insertions | Near at trajectory end | Released Top-1 / Oracle (Å) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| HTR2B 6DRY→5TVN | Official | 70 | 91 | 76 | 77 | 21 | 4 | 1.305 / 1.305 |
| | Production | 0 | 0 | 0 | 0 | 0 | 0 | 7.967 / 6.440 |
| | Original DE | 949 | 960 | 521 | 108 | 54 | 2 | 1.026 / 1.026 |
| | Blind restart | 296 | 314 | 159 | 21 | 17 | 3 | 1.030 / 1.030 |
| | Scout | 498 | 529 | 183 | 39 | 32 | 7 | 1.037 / 1.037 |
| PGR 3ZR7→1SR7 | Official | 36 | 31 | 21 | 18 | 13 | 2 | 1.373 / 1.373 |
| | Production | 40 | 61 | 47 | 2 | 2 | 1 | 2.699 / 1.756 |
| | Original DE | 31 | 45 | 16 | 3 | 3 | 1 | 2.417 / 1.881 |
| | Blind restart | 31 | 46 | 17 | 3 | 3 | 1 | 2.413 / 1.881 |
| | Scout | 51 | 64 | 22 | 3 | 2 | 1 | 2.699 / 1.317 |

Each count uses its own stage's frozen receptor-frame ≤2 Å criterion. A saved pose can move across the threshold. Each trajectory can revisit the same neighborhood many times. The totals across the three trajectories, and each stage's own denominator and continuous errors, are in search_cells.csv and search_stages.csv. Terminal counts precede cross-trajectory merging and explicit refinement. Ordinal steps and Cartesian snapshots are recoverable from search_raw/. The observer rematerializes each returned conformation on a private model copy and verifies the actual published PDBQT hash for every cell.

In HTR2B, production's nearest proposal was 4.57 Å and nearest hunt 4.79 Å. The observed loss started before any near pose was available for final ranking. Blind restart improved the best hunt over DE from 0.865 to 0.554 Å but the two released best poses were 1.026 and 1.030 Å. In PGR, 47 production hunts within 2 Å were accepted. The native save procedure produced two near coordinates, one survived to the end of its trajectory, and the near published structure ranked second. A lower minimum across all post-hunt states than stable for at least one differential engine occurred in both exposed cells.

### The prospectively opened SLC5A2 family

| Query→receiver | DE best hunt (Å) | Blind best hunt (Å) | DE near hunts | Blind near hunts | DE / blind released Top-1 (Å) |
|---|---:|---:|---:|---:|---:|
| 8HB0→8HB0 | 0.8490 | 0.8490 | 1237 | 564 | 0.9574 / 0.9574 |
| 8HB0→8HEZ | 0.9802 | 0.9802 | 876 | 391 | 1.0682 / 1.0683 |
| 8HEZ→8HB0 | 1.3744 | 1.3744 | 303 | 127 | 1.4272 / 1.4272 |
| 8HEZ→8HEZ | 1.2046 | 1.2046 | 1093 | 343 | 1.4360 / 1.4326 |

The registered prediction required strict post-hunt improvement in at least two of four cells. The observed denominator was **0/4 improved, 4/4 exactly tied** at coordinate precision. On all 12 paired SLC5A2 trajectories the first difference was the proposal at step 256, the first renewal. The engines initialized each paired random generator identically. Their raw draws can be consumed by different operations after a renewal. The five-engine common K was 8 for 8HB0 cognate and 9 elsewhere. In 8HEZ→8HB0 the official and production hunts had no near poses (best 2.77 and 2.39 Å), compared with DE's 303 visits (best 1.37 Å). The corresponding Top-1 RMSDs were 7.05, 6.48 and 1.43 Å. This demonstrates a family- and task-specific distinction between changing the search policy and changing its restart clock.

## BFGS and the fixed scoring function

The numerical tests compiled both pristine source trees. Each revision passed its own regression. Applying the child's stronger regression to the parent's source reproduced the expected failure after ten rejected line-search trials. The old default returned a nonzero step. Keep the accepted-state invariant.

The two historical solvers produced 4,194 recorded full-precision proposals across the two exposed cells. All 4,194 same-solver shadow returns reproduced the native energies, conformations, Cartesian coordinates, E/G counts and line-search flags. Both solvers evaluated every proposal, giving 8,388 solves. Four independently recorded native runs (two cells × two solvers) shared the same per-seed raw MT19937 prefix. Each pair then used the union of their raw-word tapes to replay both engines. All four repeated native traces and coordinate pools were byte-identical. Four trajectories first split in the hunt and one in the save optimizer at an identical source and proposal. In the sixth path, the common 101-step prefix agreed before the old trajectory exhausted its budget. The three HTR2B paths first split at zero-based hunt steps 23, 3 and 0. For the repaired-driver's 1,949 HTR2B proposals, applying the parent solver consumed 126,234 hunt E/G evaluations and gave 314 near returns. Applying the repaired solver used 30,765 and gave 272. On the old-driver's 583 proposals those values were 23,882/91 and 14,199/83, respectively. These are conditional comparisons at identical starting proposals, not a model for all 310 cells. The proposal-generation, near-hunt, accepted, saved, terminal-pool and publication observations from both drivers are retained in results/.

The score-only check used the immutable ligand chemical graph at the actual published coordinates. The exposed cells supplied 126 candidates (seven sources, common K=9). For each structural candidate, both historic binaries scored it with the same fixed zero unbound energy. The two evaluations printed identical energy components for all 126. The HTR2B union's first-ranked pose came from official (1.305 Å) and its best available pose was 1.026 Å. PGR's first came from production (2.699 Å), with a 1.317 Å pose also available.

The three affinity assays supplied 140 first poses from the two historical drivers and two seeds. Their 140 pairs of rescored outputs had identical printed components. In the affinity calculation the unbound energy came from each individual pose, matching the single-pose score-only convention. The median absolute difference from the published first-mode affinity was 0.001 kcal/mol, maximum 0.013. Fixing either evaluator and changing only the generator's rounded coordinates recovered BRD4 BD1 17→24/36, HSP90AA1 26→32/47, and PPARG 21→24/35, or 64→80/118. The calculation localizes this observed change to the generated/output coordinates and their consequent scores. It does not uniquely assign improved ranking to a particular local step of each ligand. All conformational scoring terms, signed pair gaps, Spearman and Kendall statistics, logs and hashes are preserved. The calculations do not measure thermodynamic binding free energies.

## Replay and costs

The existing release restores the structural jobs and inputs per ../REPRODUCE.md. The holdout data and its archived jobs use ../holdout_round. Paths below assume a full Git checkout, the matching released native binaries/objects and the frozen prepared data. Use a fresh output path for each rerun. Archive restore verifies every compressed shard, joined stream and member hash. The two archive replays reproduced all eight trace tables byte for byte. The BFGS recorder, common-tape replay and shadow work used 5.974 CPU s and 7.010 summed wall s, peak RSS 120,536 KiB across 16 launches. All 532 score-only processes used 10.059 CPU s, 21.405 summed wall s, peak RSS 112,676 KiB. The 30 five-engine observer runs used 20.158 CPU s, 21.718 summed wall s and peak RSS 546,416 KiB. These timings include observation and are excluded from comparative native frontiers.

```bash
D=benchmarks/diverse100/mechanism_round
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python "$D/verify_fixed.py"
python "$D/archive.py" restore /tmp/replay-bfgs "$D/raw"
python "$D/analyze_trace.py" --data "$DATA" --raw /tmp/replay-bfgs --out /tmp/replay-bfgs-tables
python "$D/archive.py" restore /tmp/replay-search "$D/search_raw"
python "$D/analyze_search.py" --data "$DATA" --holdout-data "$HOLDOUT_DATA" --raw /tmp/replay-search --out /tmp/replay-search-tables
for f in /tmp/replay-{bfgs,search}-tables/*.csv; do cmp "$f" "$D/results/$(basename "$f")" || exit 1; done

bash "$D/numeric.sh" /tmp/rebuild-numeric "$BOOST"
bash "$D/build_trace.sh" /tmp/rebuild-trace "$BOOST"
python "$D/trace.py" --bins /tmp/rebuild-trace --jobs "$JOBS_DIR" --data "$DATA" --out /tmp/rebuilt-bfgs
python "$D/fixed_pools.py" --bins "$BIN_MAP" --jobs "$JOBS_DIR" --data "$DATA" --out /tmp/rebuilt-fixed
python "$D/build_search_trace.py" --cache "$BINARY_BUILD_ROOT" --boost "$BOOST" --out /tmp/rebuild-search
python "$D/search_paths.py" --bins /tmp/rebuild-search --jobs "$JOBS_DIR" --data "$DATA" --holdout-data "$HOLDOUT_DATA" --holdout-jobs "$HOLDOUT_JOBS" --out /tmp/rebuilt-search
```

The population builder first links the original object kit and checks the released ELF SHA-256. It replaces only monte_carlo.o for passive observation, keeping that ELF separately identified. Its build records include compile and link commands and source/compiler hashes. The BFGS observer additionally instruments the shared local solver and raw RNG. No production code was edited.

## Subsequent assay-specific reversal under the same static evaluator

After the original BRD4 BD2 / FOLH1 native comparison was known, [the additional control](ASSAY_FOLLOWUP.md) froze every included compound, both generators, both scorers and both seeds. Across 92 distinct driver–compound–seed cells, every pair of evaluators agreed on every printed energy component for the same rounded coordinates. All 184 native score-only runs completed. They used 5.005 CPU s and 50.137 summed wall s with peak RSS 85,636 KiB at low scheduling priority. Threefold pair directions for a given generator stayed unchanged in all 150 native-to-static comparisons, including both generators. No eligible comparison tied.

| Series | Correct with old → repaired generator at fixed scoring | Pair directions gained / lost / unchanged | Spearman rho, old → repaired | Kendall tau-b, old → repaired | Empirical continuous gap MAE, old → repaired (kcal/mol) |
|---|---:|---:|---:|---:|---:|
| BRD4 BD2, 12 compounds, Ki | 29/37 → 16/37 | 5 / 18 / 14 | 0.301 → 0.119 | 0.242 → 0.121 | 0.876 → 1.240 |
| FOLH1, 11 compounds, Ki | 16/38 → 13/38 | 4 / 7 / 27 | −0.045 → −0.427 | −0.018 → −0.273 | 3.868 → 1.666 |

The largest absolute score-only deviation from original published score was 0.005 kcal/mol for BRD4 BD2 and 0.030 for FOLH1. The latter illustrates that the same coordinate change can worsen direction and reduce continuous pair-gap error. The original three assays' improvement and these two assays' declines were all recovered by retaining one evaluator and changing the generator supplying the coordinates. This post-outcome mechanism check uses the same molecules and endpoints as the native evidence.

```bash
D=benchmarks/diverse100/mechanism_round
python "$D/assay_followup.py" verify
python "$D/assay_followup.py" run --bins "$BIN_MAP" --out /tmp/rebuilt-two-assays
python "$D/assay_followup.py" verify --out /tmp/rebuilt-two-assays
```
