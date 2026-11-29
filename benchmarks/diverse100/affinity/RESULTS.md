# Three prospective, site-matched binding series

The native executables produced all 770 planned outputs across 35 compounds, three assays, two seeds and eleven configurations of ten distinct source builds. The initial ChEMBL 37 collection contains 98 labels in ten assays. Five site-matched assay candidates supplied 54 of these labels. The frozen stereochemistry and series-size criteria admitted 12 BRD4 BD1 Kd, 12 HSP90AA1 Ki and 11 PPARG Ki. Five of six ADRB2 and eleven of twelve ESR2 graphs had unspecified potential stereochemistry; their remaining singleton groups could not be ranked. One additional PPARG ligand was also stereochemically ambiguous. Input archives include the deposited receiver coordinate frame and all accepted molecules. These are newly run assay series; target-level independence depends on the structural panel's historical exposure register.

The primary comparison uses the median rank-one score at two prespecified seeds within each assay. BRD4 has 36 at-least-threefold concentration pairs, HSP90AA1 has 47 and PPARG has 35. In the table, accuracy, rho, tau-b and gap MAE each weight the three targets equally. Gap MAE uses all unequal label pairs and the fixed 298.15 K conversion in METRICS.md. Timing is cumulative CPU over 70 separate native jobs per configuration. All use the same nominal flags and these wall/CPU records come from separate, concurrently scheduled processes.

|Configuration|Correct ≥3× / 118|Target-equal accuracy|Mean ρ|Mean τ-b|Gap MAE (kcal/mol)|CPU s|
|---|---:|---:|---:|---:|---:|---:|
|Official|64|53.48%|−0.050|−0.097|1.676|86.08|
|FastDock parent|64|53.48%|−0.050|−0.097|1.676|33.74|
|Stable Pro|71|58.63%|0.109|0.089|1.292|17.71|
|Early Pro|64|53.48%|−0.050|−0.097|1.676|34.09|
|Smooth cutoff off|64|53.48%|−0.050|−0.097|1.676|17.30|
|Smooth cutoff on|51|42.53%|−0.106|−0.113|3.191|18.19|
|Before BFGS line-search correction|64|54.18%|−0.062|−0.075|1.908|17.93|
|With BFGS line-search correction|80|67.77%|0.307|0.236|1.221|17.09|
|Differential evolution|66|57.68%|0.091|0.046|1.412|17.51|
|Timed blind restart|63|55.34%|0.068|0.016|1.416|18.51|
|Persistent local exploration|64|56.13%|0.018|0.032|1.525|18.90|

Stable Pro changed the per-assay correct counts from 16 to 9 (BRD4), 29 to 36 (HSP90AA1) and 19 to 26 (PPARG), relative to either upstream source. The three-target mean change is +5.15 percentage points; the target-block bootstrap interval spans −19.44 to +20.00. With only three clusters this describes the sensitivity of these observed targets. Individual concentration pairs share molecules and cannot be considered independent repetitions.

The immediate parent and child of 2326430 differ in one production source file, src/lib/bfgs.h. The child checks the descent direction, returns zero on exhausted line search and restores the accepted state. Their controls improve from 17 to 24 (BRD4), 26 to 32 (HSP90AA1) and 21 to 24 (PPARG). This isolates the effect of that whole change on the frozen native execution; it does not isolate the individual code paths, the internal samples or the role of the scoring potential. The matched source is worth rechecking on separately held-out assay families and on the structural endpoints. Among subsequently developed versions gains were receptor-dependent. PPARG's 35 pairs particularly expose the optional smooth potential (11 correct, gap MAE 6.705 kcal/mol), using exactly the same ELF for the on/off control. Retaining the frozen neutral acids in this PPARG preparation, a nucleotide-associated Mg in 3T10, and dry rigid pockets in all three structures restricts the physical interpretation of these results.

The seed-level tables reveal instability that is hidden by the median. For stable Pro, among 36 BRD4 pairs both seeds were correct on 6, both wrong on 17, and 13 were mixed or tied. HSP90AA1 gave 25/2/20, PPARG 14/2/19. The weak-minus-strong signed gap for every pair, raw score for every compound/seed, coordinates for all modes, complete log, exit code, timing and source identity are preserved in basic/history in each registered panel. The same criterion had given stable Pro 90/187 versus official 93/187 on the older five-target archive. Keep the experiments separate when comparing coverage, receptor conditions and generalization.

## Reproduce

Run from the repository root with the project's Python, NumPy and SciPy versions.

```sh
python benchmarks/diverse100/affinity/replay_new.py --verify
```

The command extracts the four independent native-output archives into temporary directories, verifies PDBQT/log hashes and source identities, recomputes every score from MODEL 1 and reproduces each saved CSV. For a fresh run, use the build_versions.py binary path JSON, with PATHS below replaced by its path. PREP and RAW refer to new scratch directories. Repeat for affinity/nuclear_extension and use a separate RAW directory with --history for each of the two historical source plans.

```sh
A=benchmarks/diverse100/affinity
python "$A/new_panel/panel.py" run --panel "$A/new_panel" --bins "$PATHS" --data "$PREP" --out "$RAW" --jobs 3
python "$A/new_panel/panel.py" analyze --panel "$A/new_panel" --out "$RAW" --results "$TABLES"
```

Unpack the ChEMBL snapshot and use collect.py to repeat the label selection. To rebuild ligand inputs, supply the exact prepared structure directory to panel.py freeze and use the unmodified protocols. Their data and source signatures precede native runs. Keep the resulting output directories separate to verify deterministic input hashes against the recorded freeze.
