# Two independent local CPU calibrations and archived comparisons

The historical cap-only pilot in COST_PROTOCOL.md measured 174 real executions of one FABP4 cross-docking case, with one held-out seed. The official anchor, early Pro and the blind clock were the only three of eleven profiles to bracket the target CPU. Verification CPU ratios for the latter two were 1.010 and 0.894. The same-core official timing triples failed the preregistered spread threshold. There are zero accepted comparisons in this experiment. Run verify_cost.py to reconstruct every cap and decision from original receipts and PDBQT pools.

The subsequent integer exhaustiveness study in NEW_COST_PROTOCOL.md retained the independent calibration and changed the budget dimension on newly frozen panel cases. Fit the trajectory counts using reconstructed frozen inputs and the registered executables. Keep all three required stages for future rebuilds.

```bash
D=benchmarks/diverse100
python "$D/cost/trajectory_match.py" fit --repo . --manifest "$D/panel/tasks.csv" --lock "$D/panel/lock.json" --data "$DATA" --bins "$BIN_MAP" --work "$WORK"
python "$D/cost/trajectory_match.py" verify --repo . --manifest "$D/panel/tasks.csv" --lock "$D/panel/lock.json" --data "$DATA" --bins "$BIN_MAP" --work "$WORK"
python "$D/cost/verify_trajectory.py" "$D/cost/trajectory" --repo . --manifest "$D/panel/tasks.csv" --data "$DATA"
```

The third command works directly on the committed study without the original binaries, using the restored receptor-frame references. Vina output parsing and symmetry metric dependencies match the main panel. Two sites (CTSK, HTR2A) were newly introduced targets. THRB had previously been exposed. The same-engine, same-seed timing repeats gave identical published coordinates. The required number of trajectories depended strongly on the site and executable. Against four official trajectories, FastDock parent needed 27/42/28, stable Pro 33/66/39 and DE 32/63/37 for CTSK/HTR2A/THRB, respectively, with 12000 nominal evaluations per trajectory. Equal exhaustiveness can leave large measured CPU differences.

All 12 site–engine settings bracketed the discovery target. There were 12 warmups, 138 fitting launches and 72 confirmation launches. The 24 final cells comprise four engines at three sites and two distinct seeds. Fourteen of 18 nonreference/official median CPU ratios fell within the registered 0.8–1.25 interval. Five of six official triples exceeded 1.25 max/min CPU. In the remaining CTSK stratum all three ratios exceeded 1.25. As a result zero of 18 official-relative comparisons passed both timing and repeatability requirements. The primary three-way matched denominator is zero of six. All unconfirmed errors and costs remain in cells.csv.

![Measured median CPU ratios and within-program repeat spreads](trajectory/clock_confirmation.png)

The green bands show the two prospectively registered ranges. A comparison also requires deterministic pose output and a successful reference repeatability check.

As a secondary analysis after confirmation, direct_pairs.py applies the same symmetric timing and deterministic-output gates to all six engine pairs without requiring an unrelated third executable to pass. All 36 pair/site/seed results are present in secondary_direct_pairs.csv. The three FastDock-internal pairs passed in all six strata. Mean Top-1 changes (second engine minus first) were +1.008 Å for parent→stable, +1.309 Å for parent→DE and +0.302 Å for stable→DE. This is a three-site diagnostic with an already-exposed nuclear receptor and two seeds per site. These direct contrasts were calculated after examining timing failures.

archived_controls.py independently checks both previous DE/scout historical CPU confirmation panels. It verifies current binary hashes and the three identical native coordinate pools per group, using all 72 launches for the permanent baselines at the original two directions/two seeds in each study. One of eight stratified comparisons met the full joint gate. For FABP4 3FR2→2NNQ, historical seed 291419, CPU times were 0.887, 1.037 and 1.055 s. Top-1 RMSDs were 5.282, 0.989 and 1.003 Å for official, parent and stable. All eight historical strata appear in archived_controls.csv and remain separate from this release's new runs.
