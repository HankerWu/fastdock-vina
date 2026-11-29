# Scientific figures for the merged native matrix

From benchmarks/diverse100, reconstruct the merged tables with the command in native_extension/hosted/MERGE.md, or restore the archived tables with `python native_extension/hosted/science_archive.py restore /tmp/merged-science native_extension/hosted/science`. Then run:

~~~bash
python native_extension/hosted/plot_science.py /tmp/merged-science /tmp/native-figures
~~~

The paired-error forest plot uses one identical set of task IDs for all 22 estimates (11 profiles × 2 endpoints). The native value comes from the registered first-attempt selection. A task qualifies when every profile succeeded at both budgets with finite Top‑1 and Oracle coordinates and overlapping native first-attempt evidence agrees. A separately repeated failure does not admit that original first attempt. Differences use native minus low-nominal RMSD. Each target contributes the mean of its own paired task differences. The 95% percentile intervals use 2,000 target-cluster bootstrap draws with the same resampled targets for all profiles. The plotted intervals are endpoint-wise.

The CPU frontier figure uses only measured native matrix attempts from the same registered primary seed. Hardware, kernel, libraries and runner image define each merger cohort. A cohort contributes a task only if it has all 11 successful profiles for that task inside that cohort. Means give equal weight to targets within each cohort. Each point shows a measured CPU/Top‑1 combination. A configuration lies on the observed frontier when no other configuration costs less or the same and achieves the same or lower RMSD, with at least one strict improvement. Each panel uses its own task set and clocks. Timing across cohorts is incommensurate under this analysis.

paired_budget_errors.csv and native_host_frontiers.csv contain the plotted values, and inputs.json records the exact table hashes, task counts and bootstrap settings.

A zero all-profile denominator can coexist with valid two-profile comparisons within the same host cohort. Those matched pairs and their own denominators are available in host_paired_costs.csv.gz in the merged science tables. They do not supply an eleven-profile CPU frontier.
