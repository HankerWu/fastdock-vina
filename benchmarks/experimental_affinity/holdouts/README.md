# Frozen A–E affinity holdouts

This readout joins the immutable master assay identities and [split memberships](../split_membership.csv) to the [four-source process receipts](../native/results/processes.csv.gz) and [FOLR2 transfer attempts](../native/folr2_transfer/results/processes.csv). It uses successful first-mode scores, preserving the two-seed archive median, one-seed nominal reuse and one-seed native defaults as separate cohorts. All source file hashes, including both protocols and the split checksum manifest, are in [inputs.sha256](inputs.sha256). These assays were publicly disclosed and their prior research exposure is recorded in the master. No new docking jobs were required.

All 62 registered fold-by-assay cells have a [coverage record](results/coverage.csv). Nineteen cells have test records and compatible predictions. Expanding those cells by receptor, budget, execution cohort and source produces 156 strata, 344 held-out ligand predictions and 356 within-test pair records. These counts reuse compounds, assays and sometimes exact pose files across different diagnostic readouts. They cannot be treated as independent samples.

| Frozen evaluation | Method strata | Train-only fits | Defined test Spearman | Qualification |
|---|---:|---:|---:|---|
| A, grouped random | 40 | 36 | 8 | The BACE1 test pair is shared across source/receptor readouts. Direct FOLR assay cells generally have a single test molecule. |
| B, chemical components | 76 | 44 | 32 | Components use the frozen joint Murcko and fingerprint-neighbor graph. An assay receiving one test ligand has no pair ranking. |
| C, series | 0 | 0 | 0 | Every included target currently has one literature series. |
| D, target | 40 | 0 | 36 | Score held targets with the fixed docking engines. Forbid cross-target label calibration. FOLR1/FOLR2 share a receptor family and paper. |
| E, external family | 0 | 0 | 0 | The remaining candidate families are disclosed and have no qualifying unseen-family test. |

The T4L L99A experimental pilot has assigned A and D test records. Four-source docking predictions for its five ligands are absent, so both cells are explicitly unscored. Its single B component and C series remain indivisible. The FOLR competitive cell, published concentration limits, single determination and ND rows keep their frozen exclusions. The eight-compound historical BACE1 extension has no new master split and contributes no test record here.

Within each scored stratum, raw ligand ranking uses minus the native score. Every test pair, including experimental ties, has a row with score A minus score B and experimentally measured pK(B) minus pK(A). Predicted ties earn half credit on unequal experimental central values. The reliable threefold subset uses the frozen experimental pair register. A second sensitivity subset requires at least threefold separation and disjoint reported K-scale ±1 SD intervals for both ligands. Missing SDs make that sensitivity criterion unavailable. Inter-ligand SD propagation, where reported, assumes independent measurement errors and uses a first-order transformation.

The only learned readout is the unweighted fit pK = intercept + slope × (−score) on **training identities within the same assay, endpoint, receptor, budget, seed cohort and engine**. Both members of every reported test pair are outside that training set. Ranking always uses the raw native direction; a negative fitted slope stays visible in the calibration file. A/B fits need at least two training molecules with distinct scores. With two, the residual degrees of freedom are zero. pKi and pKd groups stay separate. D has no calibrated absolute or continuous pK prediction. The 95% descriptive percentile limits draw 4,096 bootstrap samples of whole held-out ligand identities and keep the trained coefficients fixed. Intervals describe test-set composition conditional on the fitted training set. The defined-draw count is reported for every metric. With one test ligand an absolute error remains observable and its empirical resampling interval collapses; it does not establish coverage for a new molecule.

For example, in BACE1 scaffold fold BACE1/CHEMBL2011981, four held ligands form five threefold-separated pairs, after two molecules supply the fit. Official/parent/stable/Halton correctly rank 1/1/4/0 on 4DJW and 2/2/0/3 on 4GID. The Halton test pKi MAEs for the train-only calibration are 5.66 and 9.53 respectively. These are enzyme Ki measurements in the secondary tier. For the direct FOLR1 pH 6.5 native-default scaffold holdout FOLR1/aminopterin, official/parent/stable/Halton give 2/2, 2/2, 0/2 and 0/2 threefold pairs. Only one ligand is left to train; no two-parameter pKd calibration can be estimated there.

The [test points](results/test_points.csv.gz), [identified training sets and coefficients](results/calibration_fits.csv.gz), [all test pairs](results/test_pairs.csv.gz) and [metrics with uncertainty and denominators](results/metrics.csv.gz) can be audited independently. From the repository root:

~~~bash
OPENBLAS_NUM_THREADS=1 python benchmarks/experimental_affinity/holdouts/verify.py
~~~

The verifier checks train/test membership globally by ligand, checks all published test predictions against the independent native compound tables, refits each calibration with Python's linear regression, recalculates rank correlations with SciPy, checks pair directions and denominators, then reproduces the complete output tables in a temporary directory.
