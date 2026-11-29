# Site-matched ChEMBL series, fixed before native search

The candidate set contains the 30 exact human Ki/Kd labels in three prespecified
assays from ../labels.csv. Only accept single connected molecular graphs with
fully assigned potential RDKit stereocentres and a successfully generated
ETKDGv3/MMFF minimum. Set aside an entire assay when fewer than four distinct
graphs remain. No selection uses docking scores. Accept the source valence,
protonation and tautomer for this first frozen comparison. Log every exclusion.
Keep other collected assays pending a site/construct-specific evaluation.

* ADRB2 CHEMBL1010734 displaces CGP1217 at the human β2 receptor. Use the
  [2RH1 carazolol pocket](https://www.rcsb.org/structure/2RH1). The receptor is
  a ligand-bound fusion construct.
* BRD4 CHEMBL3782661 measures ITC Kd on BRD4 residues 44–168 (BD1). Use
  [4QB3, human BD1 bound to Olinone](https://www.rcsb.org/structure/4QB3).
  The separate BD2 displacement assay is outside this receiver domain.
* HSP90AA1 CHEMBL1777305 displaces a tritiated resorcinol isoindoline amide.
  Its unlabeled tracer is deposited in the [human N-terminal domain
  3K98](https://www.rcsb.org/structure/3K98). Place a fixed 24 Å cube at
  the [3T10 ATP-analogue site](https://www.rcsb.org/structure/3T10). This
  heterologous nucleotide-bound structure includes the retained native magnesium
  from the receptor preparation; site and construct matching do not guarantee
  identical metal and hydration states in the assay.

Use 24 Å cubes centered on the deposited cognate ligand in each shared prepared
rigid receptor. All series ligands start from the existing graph-only multiple
ETKDGv3 conformers / converged MMFF selection procedure (fixed seed 2026).
Use the three permanent sources, one thread, exhaustiveness 2, max_evals 12000,
up to 9 modes, energy window 100, with seeds 410017 and 410029. Use the median
of the two printed rank-1 scores. Full coverage is required for any compound
score; incomplete jobs and uncovered comparisons stay in the planned denominator.
Use a half credit for ties and the parent METRICS.md denominators and 298.15 K
gap conversion. Keep independent same-assay and same-receptor groups. Archive
logs, coordinates, signed CLI identities, input hashes and actual per-process
costs. The three source configurations have a common nominal search budget.
