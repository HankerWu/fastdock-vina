# Assay-level sensitivity of the accepted-point comparison

On the first three assays, e7031e9 and 2326430 respectively scored 64 and 80 of 118 pairs in the experimental direction. The two newly run Ki series contribute BRD4 BD2 29→16/37 and FOLH1 16→13/38. Across all five assays the count is therefore 109/193 in each version. These descriptive pooled counts re-use molecules within each series and give larger assays more weight. BD1 and BD2 also share the BRD4 protein. Keep the separate endpoints and domains when interpreting the difference.

The exploratory paired 95% intervals resample the assayed compounds with replacement 10,000 times within each series and keep both engines attached to the same compounds. A pair of distinct measured molecules receives its sampling multiplicity product. A draw with no eligible directions has no defined correct fraction; valid draws are reported per row. This target-conditional exercise quantifies sensitivity to membership of the measured series. It supplies no independent estimate of between-family uncertainty. Leave-one-molecule checks use the same original threefold cutoff. The gap-error metric uses all measured pairs, including those below that cutoff.

In BRD4 BD2 the accepted-point change is −35.1 percentage points. All 12 single-molecule omissions remain negative (−42.9 to −21.4 points), whereas the compound-bootstrap interval includes zero (−76.4 to +6.2). For FOLH1 the observed change is −7.9 points and the single-molecule omission range is −16.1 to +3.2; the continuous gap MAE change is −2.201 kcal/mol. Pair ordering and magnitude need separate measurements. The continuous empirical score-gap error uses the existing experimental log-ratio convention and does not estimate a rigorously sampled free-energy difference.

~~~sh
export OPENBLAS_NUM_THREADS=1
python benchmarks/diverse100/affinity/compound_intervals.py /tmp/assay-intervals.csv
cmp /tmp/assay-intervals.csv benchmarks/diverse100/affinity/compound_intervals.csv
~~~

Two FOLH1 pairs illustrate the endpoint difference. For CHEMBL593097 (stronger) versus CHEMBL594019 (weaker), the 3.70-fold experimental ratio corresponds to a positive 0.775 kcal/mol gap under the reporting convention. The mean native score gap moved from −11.832 to +0.366 kcal/mol after the local-solver change. For CHEMBL594019 versus CHEMBL593090 the measured gap is +1.323 kcal/mol (9.33-fold); the native gap moved from +0.532 to −1.441 kcal/mol. Seven reliable pairs lost the correct direction and four gained it, while the correction of very large errors in a few pairs reduced the 55-pair mean absolute error. The molecule-pair identifiers and native scores are in holdout_round/assay/basic/pairs.csv. These are retrospective examples.
