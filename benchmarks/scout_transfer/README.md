# Human cereblon reciprocal and within-assay transfer

The persistent-scout intervention failed the independent-family criterion. In four reciprocal CRBN cases its mean published Top-1 was 11.179 Å, its mean Oracle was 7.430 Å and all four Top-1 poses exceeded 5 Å. The parent achieved 8.175 Å, 7.569 Å and three severe misses. The original differential population found better coverage and selected better poses here, averaging 6.635 Å Oracle and 9.015 Å Top-1. These comparisons use the separately registered topology sensitivity. The original preparation failed for both structures, yielding zero tested of eight planned cases per executable. The sensitivity completed all eight per executable, comprising four cognate and four reciprocal.

| Source | Cognate Top-1 / Oracle (Å) | Reciprocal Top-1 / Oracle (Å) | Reciprocal >5 Å |
|---|---:|---:|---:|
| Official v1.2.7 | 9.138 / 6.170 | 8.175 / 7.569 | 3/4 |
| Original FastDock | 9.138 / 6.170 | 8.175 / 7.569 | 3/4 |
| Production Pro | 8.658 / 6.414 | 7.167 / 5.895 | 3/4 |
| Uninterrupted DE | 4.612 / 3.471 | 9.015 / 6.635 | 4/4 |
| Blind 256-step renewal | 5.665 / 3.468 | 9.017 / 6.635 | 4/4 |
| Detached scout | 6.662 / 5.587 | 8.637 / 6.776 | 4/4 |
| Persistent scout | 7.051 / 4.738 | 11.179 / 7.430 | 4/4 |

The family was new at registration c98613d. Both measured complexes contain human CRBN and DDB1. Inputs retain one rigid CRBN chain. DDB1, structural zinc and waters are omitted, ligand torsions and rigid-body placements are searched, and the input charge and tautomer stay fixed. The two CCD graphs share a glutarimide motif. Their complete Murcko scaffolds are distinct, both absent from the 74 historical scaffolds audited. The two fixed pocket centers use the receiving complex. The 4TZ4 reference is an X-ray model; 8D7V is a 3.20 Å cryo-EM model. On these static coordinates the CRBN recognition domain alone cannot establish the energy of DDB1 binding, conformational selection, solvation or competition among microstates. Vina values use its empirical kcal/mol convention. No thermodynamic standard state, solute chemical potential, free-state ensemble or binding free energy is inferred. [4TZ4](https://doi.org/10.2210/pdb4TZ4/pdb) · [8D7V](https://doi.org/10.2210/pdb8D7V/pdb) · [Watson et al.](https://doi.org/10.1126/science.add7574)

## Input exclusions and numbering

After atom repair, distance-based covalent inference produced 1.32–1.93 Å contacts between the registered residue pairs. These contacts were 17.70–53.49 Å from a ligand atom in the repaired models. None of the four pairs is annotated as a covalent protein link. Meeko generated spurious topology, then failed to build padded residues. Its original CLI failure and its multiple-link deletion exception are both archived. The secondary test suppresses these four residue-pair assignments before the normal Meeko template operation; all repaired coordinates and the original omission and repair cutoffs are retained. Its nearest omitted nonwater atom distances are 18.523 and 17.961 Å. The closest repaired atoms are 13.087 and 8.678 Å, respectively. The native seven-way experiment used the two eligible fixed inputs. [Reviewed contacts](topology_contacts.csv) · [Preparation receipts](preparation.csv) · [All three attempts and original deposits](inputs.tar.xz)

The current SIFTS map assigns 4TZ4 chain C residues 48–428 to canonical 48–428. The PDB DBREF instead lists 47–427. 8D7V uses canonical residue numbering. Each observed Cα residue identity in both chains was checked against Q96SW2; fitting the 21 matching pocket Cα atoms gave 0.424 Å in both directions. An independent CCD parsing, stereochemical atom permutation and Kabsch alignment reproduced all 502 published RMSDs to within 4.45×10⁻¹⁴ Å. The symmetry map counts were one for LVY and four for QFC. [SIFTS and canonical sequence](numbering) · [Independent reference reconstruction](topology/independent.json)

## Where coverage and ranking failed

A post hoc common-score diagnostic froze all published poses and applied the same production ligand graph with zero unbound internal reference to each query/receiver. Each seed retained its own pool. Across the four cells 250/250 entries were in the shared domain; 180 exact coordinate sets remained after within-cell duplicate accounting. The four union Oracles in query/seed order were 3.823, 3.819, 7.161 and 4.028 Å. Common-score winners were 6.410, 6.405, 11.396 and 10.933 Å. Thus a cutoff of 2 Å was unreachable by reordering any of the published seven-source union pools. The ranking added a further mean 4.078 Å beyond the union Oracle. This does not measure unreported pre-publication minima. [Registration](RERANK.md) · [All pool winners, ties and coverage](rerank/cells.csv) · [Pose-level common energies](rerank/poses.csv)

## Costs and replay

The successful topology preparation used 30.288 CPU seconds, 45.503 summed wall seconds and 193,988 KiB peak RSS for the two deposits. The 56 docking jobs are recorded individually with CPU, wall and peak RSS. Search caps are nominal. The five Pro-derived sources log hunt, save-before-refinement and explicit refinement E/G directly. Passive official and parent observers reproduced all 16 native pools byte for byte and provide the same three counter totals separately from native runtime. Distributions include quartiles and P90/P95 using the longitudinal estimator. [Every source and rank](topology/ranks.csv) · [Individual jobs](topology/cells.csv) · [Upstream counters](topology/upstream_counts.csv) · [Best@3](topology/best3.csv) · [Distribution and cost](topology/summary.csv) · [Per-cell paired differences](topology/paired.csv)

From the repository root run the following with the same RDKit, Meeko, NumPy, SciPy, Gemmi, OpenMM and openpyxl dependencies used by the longitudinal suites. For a fresh native run extract inputs.tar.xz to INPUTS, call panel.py run INPUTS/topology WORK ARM BINARY for each of the seven arms, then panel.py collect INPUTS/topology WORK NEW_RESULTS. The frozen prepared inputs and original coordinates make offline checks independent of network access.

```sh
OPENBLAS_NUM_THREADS=1 python benchmarks/scout_transfer/verify.py
```

## New CRBN binding measurements

After the structural endpoint was disclosed, registration f749ff5 fixed an affinity endpoint, four query graphs, receiver and fresh seeds before these affinity scores. Amako et al. measured binary ligand displacement with 2.5 nM human His6-CRBN/DDB1 and 50 nM Thal-FITC, one hour at room temperature, pH 7.5. The authors converted fitted IC50 to apparent KD using the common tracer correction 1.42614564. The two compound series use different experimental reference identifiers. Within each series the reported apparent KD favors the nominal S-enriched sample. The paper documents in-assay racemization, so a sample's value does not establish an isolated stereoisomer's microscopic affinity. The Vina score treats nonpolar carbon-bound deuteria as merged hydrogens. The original S/R graphs have distinct stereochemistry; the rigid receptor and scores do not model isotope-dependent kinetics. The binding site had already been disclosed. The CC-885 scaffold and the binding endpoint are new to this panel. [Article, Fig. 3b,g and methods](https://doi.org/10.1039/D5SC01371B) · [Data, original Table S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12117711.2/SC-016-D5SC01371B-s004.xlsx) · [5HXB deposited CC-885 graph, CCD 85C](https://doi.org/10.2210/pdb5HXB/pdb)

| Within-batch pair | Apparent KD, S / R, nM | Median scout score, S / R | Weaker minus stronger |
|---|---:|---:|---:|
| Lenalidomide-d3 | 17.27 / 948.01 | −6.268 / −6.333 | −0.065 |
| CC-885-d3 | 3.09 / 400.87 | −6.647 / −6.804 | −0.157 |

The scout and stable production each got 0/2 within-batch directions correct. Official, parent and detached-scout got 1/2, while uninterrupted DE and blind renewal got 2/2. Pooling across the two batch identifiers as a prespecified sensitivity gives 2/5 threefold-separated pairs for the scout (ρ = τ-b = 0), 3/5 for each upstream and the detached control, 2/5 for production and 5/5 for DE and blind. The two primary pairs share an assay design and are a small test. The source screen retains all nine compound rows in the specified sections, including four racemates and one methyl control. All 56 native jobs completed; 16 passive upstream jobs reproduced whole native pose pools. Four ligand preparations consumed 1.579 CPU seconds and 1.587 wall seconds; the scout's eight searches used 1.730 CPU seconds, 1.831 summed wall seconds and peak RSS 130,832 KiB. [Screen](assay/screen.csv) · [Per-seed pools and work](assay/runs.csv) · [All score differences](assay/pairs.csv) · [Ranks and directions](assay/assays.csv)

An independently rebuilt candidate can repeat the eight structure searches and regenerate the four assay-ligand PDBQTs from the input CCDs before repeating all eight candidate affinity searches. Run `python benchmarks/scout_transfer/native_replay.py /absolute/path/to/vina`. [Rebuild replay receipt](native_replay.json)
