# Historical evidence and fixed-coordinate tests

All experiments in this directory use disclosed cases. The first new calculation rebuilds old results from their raw archives. The second measures identifiable pH responses in published direct ITC data. The third runs native score-only evaluations of the already saved FOLR1 poses. None increases the independent external-test denominator.

| Historical observation | Fresh check and scope |
|---|---|
| FKBP12, ligands 5 and 6 | Primary Table II, p. 9927, reports apparent inhibition constants of 110 ± 20 and 12 ± 5 nM in a coupled protease assay. Rebuilt 234 coordinate projections and the 26 top-pose comparisons; 21 favor the weaker ligand. Seven of those have favorable fixed-backbone substitution, 14 unfavorable. The 26 configurations share one measured difference. The experiment here used AD4. Its charge/desolvation and additive TORSDOF terms must be interpreted using the AD4 equations. [Original paper](https://doi.org/10.1021/ja00075a008) · [raw provenance and separate charge/geometry checks](../../affinity_conditioning/README.md) |
| Galectin and kinases | Reconstructed the 500 primary first-pose records, the 1024-node conditional scores and the independent exchange-difference check. Unrepairable reliable reversals (native → joint): Gal1/Gal3 3→1 of 4, AURKA/CHEK1 1→1 of 10, AURKA/S6K1 5→7 of 8, CHEK1/S6K1 3→4 of 6. The signed exchange contrast cancels a target constant and a ligand constant at a common score scale. Multiple model errors can give the same residual. [Peterson et al., Table 1, competitive FP](https://doi.org/10.1021/acs.jmedchem.7b01626) · [Davis et al., Supplementary Table 4](https://doi.org/10.1038/nbt.1990) · [per-pair records](../../affinity_exchange/results/) |
| MGAM | Reconstructed the coordinates and symmetry-corrected RMSD of 8,192 proposals in two generators, four receptor/ligand directions and two seeds. Three anchor-generated near poses ranked 84, 36 and 80 before retention (in the original paired order); zero survived the top-eight filter. 128/128 native optimizations returned, and one uniform endpoint failed the fixed-ranking eligibility check. Keep that distinction in the denominator. For all 16 nonempty cell-level pools, see the cumulative distributions including Q1, median, Q3, P90, P95, common K, Oracle, regret and time. The 16 four-source default free searches were a separate historical experiment. [All transforms and endpoint rows](../../research_rebuild/mgam/anchor/results/) · [default free searches and fixed-union rankings](../../research_rebuild/mgam/defaults/) |
| RBP4 | Reran the 47-pose, 19-site water sum and the independent split enumeration. OpenMM Reference evaluated six explicitly rebuilt occupancy masks at each pose (282 energies). All pose ranks agreed. A convex combination of three competitors beats each near pose throughout the positive uniform-water-activity domain. The minimum margins are 12.029, 24.458 and 9.991 kJ/mol. The fixed sites, fixed orientation, frozen solute and common measure condition this certificate. [Layer distributions and geometry](../../research_rebuild/physics/results/) |
| BACE1 and FOLR1 | The four-arm replay and seed-level results in [native](../native/) distinguish archived measurements, new process attempts, receptors, pH strata and budgets. |

## FOLR1 as a test of condition-dependent binding

For each ligand with direct ITC at both pH values, define r = pKd(7.4) − pKd(6.5). Wibowo et al. report at least three titrations per protein–ligand pair. The paper identifies a competitive experiment for high-affinity folate, so it cannot enter this paired direct-titration comparison. The two same-assay within-pH rankings remain separate. [Table 1 and methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3780903/)

| Ligand | r, measured log10 units | Simultaneous extrema using each printed ± value |
|---|---:|---:|
| Aminopterin | 0.038 | −0.045 to 0.121 |
| Methotrexate | 0.132 | 0.074 to 0.190 |
| Pemetrexed | 0.388 | 0.123 to 0.715 |

The four frozen scoring arms reuse exactly the same per-ligand input at both pH values. Any common receptor offset allows one response for every ligand. For aminopterin minus pemetrexed the measured response contrast is −0.350, with error-box extrema −0.760 to −0.002. The upper endpoint is close to zero on the precision of the published measurements. A model assigning this pair one pH-invariant gap incurs at least 0.175 pK units of error on one of the two central gaps, even if fitted to both. The two other pair boxes straddle zero. These deterministic error boxes have no asserted confidence level. Exact replicate covariance and raw titrations would be required for inference about the population difference. [All results, including the weaker contrasts](linkage.json)

A falsifiable physical alternative is to link the observed association constant to the proton binding polynomials of complex, free receptor and free ligand, with independently specified microscopic pKas or independently evaluated state free energies. In a common convention the factor multiplying a reference-state association constant is Q_complex/(Q_receptor Q_ligand), with consistent standard states, hydration and proton activity for every term. Ligand-independent receptor effects cancel from pair-response differences. Both a ligand-dependent complex term and a free-ligand term can survive. Measure or compute these state weights independently before using the published pH contrast for a fixed-pool transfer check. Subsequent tests need another pH/series, enough precision to resolve this small response and a new family. This round assigns no pKa or causal residue. [Related independent ligand and protein titration evidence](../../proton_linkage/README.md)

## Vina terms at common coordinates

The production src tree defines heavy-atom surface distance d = r minus the sum of the two XS optimal radii. Below the 8 Å center-distance cutoff the Gaussians are exp(−(d/0.5)²) and exp(−((d−3)/2)²). Contact overlap contributes min(d,0)². Hydrophobic pairs use a linear ramp from full strength at d=0.5 Å to zero at 1.5 Å. An eligible donor/acceptor pair uses a nondirectional ramp from full strength at −0.7 Å to zero at 0. Ordinary Vina score weights are −0.035579, −0.005156, +0.840245, −0.035069 and −0.587439, respectively. The separate glue term applies to the macrocycle closure representation. The stable implementation divides the inter + intra − reference quantity by 1 + 0.05846 × active heavy torsions. Local score-only self-reference and the docking pool reference can differ. Inspect the exact source and inputs for other variants. [Potential functions](../../../src/lib/potentials.h) · [full scoring](../../../src/lib/vina.cpp) · [torsion count](../../../src/lib/conf_independent.cpp) · [original scoring study, 2010](https://doi.org/10.1002/jcc.21334)

We held the 4LRH receptor and the first published coordinate file per ligand and arm at seed 89513 fixed. The same authenticated stable binary evaluated the full score and the native weighted contribution of each of five terms separately at each of the 16 inputs. All 96 score-only calls returned. The summed intermolecular columns reproduce the complete intermolecular score to 0.002 native score units, consistent with three-decimal output. Total, internal, torsional and unbound readouts are preserved alongside each contribution. Centering the four ligands gives rank 3 for five term columns in every arm. At least two parameter directions are unidentifiable from those within-assay contrasts even with exact labels and a fixed torsion convention. Additional seeds or identical arm outputs do not create additional measured labels. Inferring unique solvent or entropy contributions from these effective weights would require independent observables. [Native score table](fixed_scores.csv) · [singular values](fixed_summary.json) · [96 argv and logs](fixed_logs.json.gz)

## Reproduction

From the repository root run the following commands. Give each replay its own output directory. The upstream source verifier requires Git objects from the repository history. OpenMM Reference performs real energy evaluations; timings vary by host. The fixed scorer reads authenticated, archived coordinate files from the existing native archive and reuses its prepared receptor. Consult the [native README](../../research_rebuild/native/) for the three published ELF controls and runtime libraries.

```bash
D=benchmarks/experimental_affinity/history
W=$(mktemp -d)
python "$D/replay.py" "$W/rebuilt" "$W/replay_receipt.json"
python "$D/linkage.py" "$W/linkage.json"
cmp "$D/linkage.json" "$W/linkage.json"
python benchmarks/research_rebuild/native/archive.py unpack "$W/study"
python "$D/fixed_components.py" "$W/study" "$STABLE_ELF" "$W/components"
cmp "$D/fixed_scores.csv" "$W/components/fixed_scores.csv"
```

[Replay receipt with commands, hashes and OpenMM diagnostics](replay_receipt.json)

The [historical file inventory](inventory.csv) records 8,732 tracked files and 647 Markdown files at the starting commit, grouped by benchmark or document. It includes trees identified by affinity and target paths and directories containing Markdown that mentions an experimental endpoint. Each row commits to the ordered paths, Git blob IDs and sizes. Regenerate it with `python benchmarks/experimental_affinity/history/inventory.py`. The narrower executed checks and their denominators are enumerated in the replay receipt.
