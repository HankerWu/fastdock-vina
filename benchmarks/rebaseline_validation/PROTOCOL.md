# External validation and timing of the unquenched-walk experiment

Freeze the candidate described in ../rebaseline_search/PROTOCOL.md before docking. Register the following receptors, ligand components in RCSB PDB/CCD, in this order. For each target apply the existing dry, single-chain preparation and exclusions in geometry_metric/panel.py, using the first ligand copy. No replacements. Keep failures, original deposits, prepared files and commands. A cross-reference is a ligand transferred by pocket C-alpha superposition, not a second observed ligand pose.

| Target | First deposit | Second deposit | Independence |
|---|---|---|---|
| BCL2L1 | 4QVX / 3CQ | 3ZLR / X0B | New structural pair for this study |
| NUDT1 | 4N1T / 2GD | 4N1U / 2GE | New pair; 4N1U previously used; same inhibitor series |
| DPP4 | 1X70 / 715 | 2ONC / SY1 | Known family; register pair before observing this candidate |

Run each eligible cognate and within-target reciprocal direction with seeds 85231, 85237, 90101, 90103, 90107, 90109, 90113, 90119, four actual engines, CPU=1, three workers, 12000 E/G limit per worker, nine modes. Analyze all eight seeds, target means, tails, best@5, oracle and regret; disclose missing directions. Use RMSD symmetry and deposited chemical graphs. Measure all subprocesses. Multiple seeds of one structure are not independent external cases. An increase in aggregate reciprocal mean or P95 versus either upstream control or deployment rules out a claim of overall superiority; an inconclusive or incomplete family panel cannot establish promotion.

In a separate cost experiment, use both fixed FABP4 cross directions (2NNQ/3FR2), without selecting on runtime or pose. Under one pinned allowed CPU, run all four sources per direction, native nominal options with max_evals 4k and 48k, seed 74317, three repeats per endpoint. Select the geometric midpoint of the intersection of median CPU ranges, only when every slope is positive and intersection has nonzero width. Linearly interpolate integer E/G budgets between observed CPU endpoints. Freeze before seed 93563, then run three repeats per engine with seed 93563 and report all outcomes. Accept a direction only if all confirmation medians are within [0.8,1.25] times that target and all confirmation max/min CPU ratios are <=1.25. Discovery and confirmation are new runs; no new search budget enters an ordinary nominal comparison. Report CPUs, stage counters where available, and actual failures. Timings are whole CLI times, wall durations are per job. No production change on mechanism data alone.
