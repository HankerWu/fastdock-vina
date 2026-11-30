# FOLR2 known-site transfer

The [protocol](protocol.json), old [cohort manifest](cohort_at_freeze.sha256), [8 Table 1 cells](frozen_cells.csv) and prepared input hashes were fixed before predicting the Wibowo FOLR2 cells. The transfer uses the four archived FOLR1 dianions unchanged, the same four ELF identities, seed 89513 and the nominal exhaustiveness-2, cap-12,000 recipe. It holds the receptor conformation and ligand microstates constant across pH. The same assays and ligands are publicly disclosed and the closely related receptors share a binding pocket. The generalization labels in the master split apply.

The [deposited 4KMZ coordinates](4KMZ.pdb.gz) were verified against the structural source manifest. The original Diverse100 Meeko 0.8.0 protein procedure produced the rigid receptor from chain A. The 26 Å box is centered at the mean of the 32 deposited FOL heavy-atom coordinates (31.021781, 47.683750, 47.777906 Å). This is a known-site transfer. The independent starting ligand conformers come from the FOLR1 benchmark input archive. All deposited heavy atoms in the 8 Å pocket shell passed its completeness test. Two proximal deposited waters were omitted by the dry-receptor protocol. Four incompletely modelled distal residues, A:40, A:56, A:74 and A:120, were omitted by Meeko; minimum deposited heavy-atom distances to FOL are 18.16, 19.72, 9.66 and 10.00 Å. [Full Meeko preparation log](prep.log) · [Preparation receipt](preparation.json)

All 16 docking processes completed. At pH 7.4, Kd for methotrexate, pemetrexed and aminopterin is 40 ± 7, 54 ± 17 and 144 ± 5 nM. Only aminopterin/methotrexate is at least threefold separated; all four engines reverse it. Over all three exact pairs, official/parent/production/Halton are 0/3, 0/3, 1/3 and 0/3 correct, with Spearman −1, −1, −0.5 and −1. The measured pKd advantage of methotrexate over aminopterin is 0.5563 with approximate independent-error SD 0.0775. The four score differences preserve their native units in [the complete pair table](results/core_pairs.csv). Estimating a two-coefficient calibration after holding two ligands out of three is impossible. At pH 6.5 only methotrexate (332 ± 64 nM) has an exact repeated direct value in the core. The 323 nM pemetrexed singleton remains secondary. Aminopterin has no determination. The folic acid values at both pH are published upper-limit estimates and enter only the [measurement audit](results/measurement_audit.csv).

The [cross-receptor exchange table](results/isoform_exchange.csv) uses within-arm score differences on 4KMZ and 4LRH from identical ligand states at one seed. Aminopterin and methotrexate tie at both 65 nM on FOLR1 pH 7.4. On FOLR2, methotrexate gains 0.5563 pK units relative to aminopterin. The two receptor preparations and experimental constructs have distinct uncertainties; exchange differences are descriptive. These empirical scores do not give a thermodynamic decomposition.

The [raw inputs, full outputs, logs and receipts](raw.tar.xz) include 20.85 CPU seconds of docking across this small panel. The [cost table](results/costs.csv) reports all 16 stock attempts by arm, with CPU, per-process wall time, peak RSS and the available stock stage counts. This transfer did not run an additional upstream observer; those eight jobs have unmeasured stage counts.

Run the following from a clean checkout. The last command compares every output statistical table with a fresh unpack. To rerun docking, unpack raw.tar.xz into a scratch directory, copy only its inputs subdirectory into a new working directory, then run run_transfer.py with the repository, new directory, source-locked bin directory and Halton ELF.

~~~bash
D=benchmarks/experimental_affinity/native/folr2_transfer
gzip -dc "$D/4KMZ.pdb.gz" > "$workdir/4KMZ.pdb"
OPENBLAS_NUM_THREADS=1 python "$D/prepare.py" . "$workdir/4KMZ.pdb" "$workdir/new_inputs" "$workdir/receipt.json"
cmp "$D/preparation.json" "$workdir/receipt.json"
OPENBLAS_NUM_THREADS=1 python "$D/readout.py" . benchmarks/experimental_affinity/measurements.csv
~~~
