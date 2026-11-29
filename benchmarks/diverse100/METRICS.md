# Prespecified structural and affinity endpoints

Each run is one task, distinct source executable, random seed and budget regime.
Compute heavy-atom RMSD in the receiver frame over the frozen chemically
equivalent full ligand mappings. Never superpose the predicted ligand. For
cross-docking the target reference has already been transformed by protein
alignment. Use the full set of validated serials in every published model.
Save every rank, RMSD and printed score, top 1, best of the first 3/5 available
modes and full published pool oracle. Preserve standalone regime, dataset split
and task type throughout. Native defaults can publish different pool sizes.

Success includes the boundary at 2 Å. On each attempted job classify a top-1
hit, a hit only lower in the pool, no hit in the published pool, or an empty,
failed, timed-out execution. Preserve incomplete schedules and report planned vs
executed separately. A published-pool miss can arise during sampling, filtering,
refinement or truncation. A ranking miss identifies an available near-native
alternative. Flag top-1 RMSD >5 Å and receptor–ligand interpenetration at minimum
heavy-atom distance <1.0 Å; the latter is a narrow gross-clash check. Other
stereochemical, torsional and energetic plausibility failures remain unassessed.
Continuous error and severe-error fractions use evaluable poses; report
completion separately. Binary success uses all attempted jobs, counting
execution failures as zero. A planned attempt still pending has unknown outcome.

Summarize sample-, target- and class-weighted means. Target means weight
observed task/seed cells equally. Class means give equal weight to their targets.
Produce continuous quantiles/ECDF and separate target, family and task strata.
Compare runs on identical task/seed/budget/split/structural-task keys.
For paired deviations calculate per-target means then resample whole targets with
replacement 2,000 times with random seed 20261129 and report 2.5th and 97.5th
percentiles; suppress limits for fewer than two targets. Highly related targets
are correlated. Small panels and exploratory subgroup intervals do not establish
generalization. Record per-run CPU, wall time, peak RSS, and native joint E/G
counts where measured. Missing counters remain missing. A cost/accuracy
frontier requires identical observed task/seed support and complete valid
measurements. Compare CPU time and target-equal top-1 RMSD. Record differences
among repeated seeds within the same task/engine/regime. Never pool native
defaults, equal nominal budgets and separately calibrated costs into one estimate.

Keep each affinity target, assay, endpoint (Ki or Kd) and receptor separate.
Compare median rank-one scores across registered seeds to exact measured nM
labels within the same stratum. Report Spearman rho, Kendall tau-b and fractional
directional credit (1/0.5/0) for at least threefold measured differences. This
separation is a proxy for an experimental margin; uncertainties may be missing.
For all unequal measured pairs also report signed score gaps and their error
against R × 298.15 K × ln(K_weak/K_strong), using R = 0.00198720425864
kcal mol⁻¹ K⁻¹. The common temperature is a descriptive conversion for the scale
of assay differences. Empirical Vina scores have no established two-phase free
energy reference and this statistic is not a calibrated free-energy error.
Keep historical results on development-exposed targets separate from new
measurements and new targets.
