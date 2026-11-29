# Independent structural replay and secondary geometry screens

The primary protocol and cutoffs are in METRICS.md. audit_structure.py uses the
actual emitted heavy-atom coordinates and the already frozen complete
reference mappings in the receptor frame. A separate tensor contraction
checks each symmetry minimum and printed score at every rank. A second
nearest-neighbour lookup checks actual nearest contacts to the prepared
receptor. Source, seed, flags, references, coordinates, CPU/wall time and
counter coverage are bound to each native receipt. SHA-256 of the full
published PDBQT establishes when all modes, their order and their scores
are byte-identical.

Use overview.py's primary-seed overview and contrast tables as claimed
values. Recompute each task stratum and every sample/target/category mean.
Subtract each paired run on common observed support, aggregate within
target, and bootstrap entire targets. A second implementation tabulates how
often each target is drawn in the 2,000 registered resamples. Check all
limits and nondominated CPU/RMSD points. Engine pairs with missing outputs
retain their actual denominators. The source code for the two independent
statistical reductions has no shared aggregation or bootstrap routine.

The tables additionally decompose each paired continuous Top-1 difference
into (i) the difference between the best RMSDs in each published pool and
(ii) the difference between the two rank-one penalties relative to those
minima. A second column set truncates each pair of output lists to
K = min(n_left, n_right) and repeats the same decomposition. This matches
the number of reported modes. Positive differences denote larger errors in
the first named engine. These algebraic identities quantify availability and
selection in the published pool. They cannot identify specific upstream
sampling, filtering, refinement or score mechanisms. Compare the BFGS parent
and child, cutoff on and off in the same executable, production vs DE, DE vs
blind restart and blind restart vs persistent local exploration in their own
source contexts. Some comparisons change multiple source decisions. The
matched-prefix and conditional breakdowns are secondary diagnostic analyses.

## Exploratory ligand checks

check_pose_geometry.py was added after the primary freeze. It tests each valid
published pose on the Meeko SMILES-to-PDBQT mapping for its original prepared
ligand. The crystal pose and docking output do not determine the cutoffs. The
numbers below are transparent, deliberately conservative diagnostic thresholds,
with no calibrated sensitivity estimate.

* Flag a mapped covalent bond when the distance departs from the independently
  prepared ETKDG/MMFF input by **both** >0.30 Å and >20% of its original length.
  Rigidity-preserving transformations pass. A macrocycle ring-closure error can
  change a bond crossing rigid fragments.
* For all ligand-heavy pairs separated by at least four graph edges, flag any
  interatomic distance below 0.55 times the sum of RDKit's two element-specific
  van der Waals radii. This is an extreme intramolecular interpenetration test.
* For explicitly assigned tetrahedral centres, compare the signed oriented
  heavy-neighbour volumes of input and output using the same bond graph order.
  A centre with three heavy neighbours uses its central atom as the fourth
  point; a centre with four uses all four neighbours. Flag a sign change only
  if both absolute determinants exceed 0.2 Å³. The test requires a stable
  nonplanar input and excludes tetrahedral centres without explicit source
  assignments. Collapsed near-planar centres and double-bond stereochemistry
  are outside this screen.

Tables separate top-1 from all returned modes, single-seed from repeated
runs, eligibility from flags and completed from attempted jobs. Report extreme
protein–ligand interpenetration (<1.0 Å) separately as originally prespecified.
A zero flag count under these screens leaves moderate clashes, torsional strain,
water/metal/protonation errors and interaction energetics unresolved. Each row
in flagged_poses.csv.gz links an individual native rank to the observed metric.

## Secondary stratification and dependence checks

secondary_structure.py pairs the same 12 preregistered tasks within each
engine by two budget settings (native minus nominal with a common seed) and
two seeds (repeat minus primary with a common budget). The per-engine
directional counts here use tasks. All mean differences and resampling
intervals use targets. Primary-seed nominal results also retain separate
cognate, cross and apo strata. For different receptors the reported bins use
the local fitted Cα RMSD from release/alignments.json or panel/admitted.json:
<0.5, 0.5 to <1.0 and ≥1.0 Å. The cognates share their own crystal frame.
The bin cutoffs are secondary; fitted backbone displacements do not resolve
side-chain movements or unmeasured apo ligand poses.

dependency_sensitivity.csv keeps the target-equal Top-1 estimand and resamples
whole connected components of the already frozen family/pocket/scaffold graph.
For each bootstrap draw, divide the sum of observed target effects within
drawn components by the total number of drawn targets. The same estimator
also omits one component at a time; limits are the minimum and maximum
leave-one-component-out estimates. Across 100 targets, 40 graph components
contain observed cases and the largest contains 48. Percentile intervals
based on this highly uneven graph are descriptive sensitivity analyses.
The primary intervals resample individual targets under METRICS.md.

## Commands

With receptor/ligand/reference files and the native cache restored, use the
following commands from the repository root. RAW contains runs.jsonl and jobs,
TABLES contains evaluate_poses.py results and OVERVIEW contains overview.py
results. The second command requires RDKit and NumPy. Use single-threaded
BLAS when running the resampling audit.

```bash
B=benchmarks/diverse100
OPENBLAS_NUM_THREADS=1 python "$B/audit_structure.py" "$B/panel/tasks.csv" "$B/release/complexes.csv" "$DATA" "$RAW" "$TABLES" "$OVERVIEW" "$AUDIT"
OPENBLAS_NUM_THREADS=1 python "$B/secondary_structure.py" "$B" "$TABLES" "$AUDIT"
OPENBLAS_NUM_THREADS=1 python "$B/check_pose_geometry.py" "$B/panel/tasks.csv" "$DATA" "$RAW/runs.jsonl" "$GEOMETRY"
```
