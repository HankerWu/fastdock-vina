# Four-source affinity replay and new FOLR1 runs

Starting production source is 1c672a8e2ce12c7a16e20172a3315ea5a19c23d8. The research arm is the previously registered Halton source b3c5e4696f62319a0bf4e59b252b61298bfda8c3 with its explicit activation switch. The four source commits, source trees, benchmark ELFs, ligand/receptor hashes, seeds, budgets, and historical exposure are locked in [protocol.json](protocol.json). The original ChEMBL enzyme inhibition strata and Wibowo direct ITC pH strata keep distinct labels and units. Each PDBQT used the frozen chemical preparation. For all four engines, more negative first-mode native scores (nominal kcal/mol) indicate stronger predicted affinity. The historical analysis takes the per-ligand median across two prespecified seeds. Published uncalibrated differences use score A minus score B. Experimental differences use pK(B) minus pK(A).

## Measured outcomes

The four reference programs completed 32/32 new single-CPU jobs, four molecules × four sources × two budgets at seed 89513. All 16 nominal output **full pose files** match their historical SHA-256s. The 16 default outputs are newly measured at this seed on the same prepared inputs. Elapsed CPU summed over jobs was 1018.84 s. Every attempt, command, log, pose, process timing, high-water RSS and available source-specific counters is in [raw.tar.xz](raw.tar.xz). After a separate passive-observer rerun, all 16 fresh upstream jobs have authenticated stage counters. The three counters represent instrumented Vina hunt, second/local and explicit refinement evaluations; the flags and source implementation are documented in the prior native experiment. The process table counts each job once even though both pH strata use the same predictions. Reference CPU and RSS are process measures; concurrent jobs and compilation affect timing.

| Assay and iteration | Separated pairs | Official | Parent | Production | Halton |
|---|---:|---:|---:|---:|---:|
| BACE1 CHEMBL2015090, 4DJW, historical two-seed nominal | 14 | 2 | 2 | 7 | 1 |
| BACE1 CHEMBL2015090, 4GID, historical two-seed nominal | 14 | 4 | 4 | 9 | 8 |
| FOLR1 6.5, historical two-seed nominal | 4 | 3 | 3 | 2 | 4 |
| FOLR1 6.5, fresh one-seed nominal | 4 | 3 | 3 | 2 | 0 |
| FOLR1 6.5, fresh one-seed default | 4 | 4 | 4 | 2 | 2 |
| FOLR1 7.4, historical two-seed nominal | 2 | 2 | 2 | 2 | 2 |
| FOLR1 7.4, fresh one-seed nominal | 2 | 2 | 2 | 1 | 0 |
| FOLR1 7.4, fresh one-seed default | 2 | 2 | 2 | 2 | 2 |

The six-compound BACE1 table refers to one enzyme Ki assay. The separately tabulated eight-compound CHEMBL2155063 historical extension uses legacy ChEMBL labels. It has no independently certified new direct-core label set in this pass. For FOLR1 at pH 6.5 the respective historical Spearman values are 0.8, 0.8, 0.4 and 0.6. At the single matched seed they are 0.8, 0.8, −0.2 and −0.8 for nominal and 1, 1, 0.2 and 0.4 for default. A result on four shared-molecule pairs is strongly sensitive to budget and seed aggregation. At pH 7.4, aminopterin and methotrexate have equal central Kd. That tie is present in the all-pairs table. Each pH uses exactly the same fixed dianions and receptor coordinates.

At pH 6.5 and default settings, the per-arm fitted leave-one-ligand-out pKd MAEs were 0.128, 0.128, 0.747 and 0.793. The leave-both-ligands-out continuous pair MAEs were 0.216, 0.216, 1.224 and 0.978 pKd, respectively. These fits use four previously disclosed molecules, with only two training molecules per pair. For the individual seed nominal Halton run, the fitted pair MAE rises to 7.566 pKd. Unconstrained slopes in tiny folds are unstable, including slope reversals. At pH 7.4 a fitted two-parameter pair prediction is undefined because a fold has just one training ligand. Each observed/predicted point and every split-appropriate delta can be inspected in the tables. No model was selected from these fits.

## Work accounting and observer failures

The new FOLR1 subset has full hunt/second/explicit counter coverage in 32/32 stock jobs. The 16 production/Halton counts come directly from their raw logs. For the other 16, the appropriate [upstream passive observer](../../transition_validation/counters/) emitted 2/2/1 stage records in each nominal cell and 8/8/1 with default settings. Its full output PDBQT must hash to the independently archived stock output before attribution. A separate [certificate](results/observer_certification.csv) records stock/observer ELF and pose identities and observer resource use. The [costs table](results/costs.csv) gives stock CPU sum, sum and median of per-process wall times, peak RSS and measured stage counts with their denominators. These counters are native objective-and-gradient callback evaluations in the named optimizer stages. They exclude grid construction and do not measure every arithmetic evaluation or machine instruction.

| Budget / arm | Hunt | Second | Explicit | Stock CPU s, 4 compounds |
|---|---:|---:|---:|---:|
| Nominal, official | 73,754 | 22,451 | 1,985 | 13.99 |
| Nominal, parent | 73,754 | 22,451 | 1,985 | 4.44 |
| Nominal, production | 91,045 | 5,203 | 853 | 1.82 |
| Nominal, Halton | 50,460 | 45,628 | 761 | 1.99 |
| Default, official | 38,616,588 | 115,648 | 1,739 | 397.04 |
| Default, parent | 38,616,588 | 115,648 | 1,739 | 294.52 |
| Default, production | 30,499,212 | 33,820 | 891 | 205.13 |
| Default, Halton | 9,154,329 | 9,140,294 | 948 | 99.91 |

The first 16 observer attempts exited zero but emitted no pose in the intended output directory. A symbolic inputs directory caused the executable to resolve its relative output into a different working directory. All [16 failed receipts and logs](failed_observers.tar.xz) are preserved, with 860.12 total CPU seconds charged solely to observer failure. The corrected runner populated a physical inputs directory, restored stock outputs from the pre-observation archive, and reran all 16 observers, using 789.28 CPU seconds. Each passed the file-hash and telemetry checks. The original failed-attempt counts contribute zero authenticated measurements. Old historical process rows without telemetry retain missing values.

## Data and uncertainty

The historical archive contains 320 affinity jobs across five configurations, of which 256 use the designated four arms. All 256 completed. The fifth IID setting shares candidate source and is retained in the original archive. Those 256 jobs use 18 compounds, two BACE1 assays and one FOLR1 study. The present tables include 32 fresh jobs, giving 288 process rows, 336 pH-expanded per-seed observations, 196 ligand-level stratum predictions and 452 pair rows including ties. Grouping is by assay, endpoint, pH, receptor, engine, budget and cohort. In the historical BACE1 diagnostic, counts from two receptors share experimental labels.

[Statistical definitions](analysis_protocol.md) govern [all pairs](results/pairs.csv.gz), [all compounds and out-of-fold calibration points](results/compounds.csv.gz), [seeds](results/seeds.csv.gz), [cost and status per process](results/processes.csv.gz), [complete assay metrics](results/metrics.csv), [within-Murcko diagnostics](results/scaffold_metrics.csv.gz), and [paired candidate minus control contrasts](results/paired_contrasts.csv.gz). Confidence limits use 4,096 ligand-resampling draws per stratum and report defined draw counts per metric. All results are descriptive of disclosed data. All-in-one-ligand draws do not have defined rank correlations. Quantiles conditioned on defined draws can be extremely wide or collapse if every observable pair aligns. This interval cannot establish prospective prediction coverage. Distinct scaffold and family external tests require other cohorts.

The [crosswalk](results/measurement_links.csv) confirms all seven direct FOLR1 cells and all six BACE1 Ki records against the new master table by exact experimental identity, parent ligand, endpoint, unit conversion, pK and reported SD where available. Eight additional BACE1 labels retain their historical-extension status. The 13 matched experimental cells are weighted once regardless of the number of receptor/engine/seed rows.

All four sources were compiled again on the current Linux executor. The Halton rebuild reproduced the benchmark ELF byte-for-byte. The [three separate static-control ELFs](build/compiled-controls.tar.xz) have their own hashes. Each was physically rerun against its original dynamic baseline in the pre-registered 4LRH structural check at seed 410017. All three matched the exact archived multi-pose file, nine modes each. The six additional build-check processes have their own [raw logs, receipts and poses](build/receipts.tar.xz) and are excluded from the 32 affinity runs. [Build and run identities](build/source_checks.csv) · [All 27 mode comparisons](build/modes.csv) · [Candidate compile log](build/candidate.log).

The [FOLR2 transfer](folr2_transfer/README.md) adds 16 separately frozen, new nominal jobs on PDB 4KMZ after the experimental cohort and splits were locked. It uses the same four ligand microstates and same source identities.

## Reproduce

From the repository root, Python with NumPy and existing Diverse100 runtime dependencies can reproduce all tables directly from full raw poses and verify four source identities and checksums.

~~~bash
D=benchmarks/experimental_affinity/native
OPENBLAS_NUM_THREADS=1 python "$D/verify.py"
~~~

The original ELF restoration and source rebuild procedures are in [the prior native experiment](../../research_rebuild/native/README.md) and [source controls](../../research_rebuild/source_controls/README.md). The three dynamically linked reference binaries are already archived in the [hosted engine bundle](../../diverse100/native_extension/hosted/engines.json). The independently source-rebuilt candidate is in [candidate.vina.xz](candidate.vina.xz). To rerun 32 fresh jobs with the four locked reference ELFs, create a new working directory using the commands below. Supplying an existing matching directory resumes completed receipts.

~~~bash
D=benchmarks/experimental_affinity/native
xz -dc "$D/candidate.vina.xz" > "$workdir/candidate"
chmod +x "$workdir/candidate"
python "$D/run_subset.py" . "$workdir/study" "$archived_bin_dir" "$workdir/candidate" --jobs 5
python "$D/observe.py" . "$workdir/study" --jobs 5
OPENBLAS_NUM_THREADS=1 python "$D/analyze.py" . "$workdir/study/original" "$workdir/study" "$workdir/recalculated"
~~~

A new native run has its own measured wall time, CPU and RSS. Scientific receipts, executable and input hashes, and matched-seed output identity remain independently checkable. Source rebuild command lines and compiler/Boost identities are archived in the build material and [environment.json](environment.json).
