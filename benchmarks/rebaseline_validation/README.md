# Rebuilding the search baseline

The deployed source on entry and exit is 1c672a8 (src eda07a749c7ddee37142e57976ff8fa509860d0c). The research candidate uses an accepted pre-minimization walk coordinate and a separate, correctly optimized state for energy, saving, and publication. Its exact local Git object is 66e616972d30057f82f773d4ccdb98c4b088a784 in [the portable bundle](../rebaseline_search/candidate.bundle). The [published source commit](https://github.com/HankerWu/fastdock-vina/commit/b31e1cab796d955aec828ca4bd8b877b9029ea3a) has the same root tree (066cbb0129f1daf0348b933a3115e51401d26a49), src tree (651fa120e1a7a406210df832d7f5c6817c3fe15e) and parent. GitHub assigned the published commit a different identity. See [four binary identities](builds.json), [native builds](builds/), [candidate rebuild](../rebaseline_search/rebuild.json) and [frozen protocol](PROTOCOL.md).

| Top-1 mean in Å | Official 1.2.7 | FastDock parent | Production | Research |
|---|---:|---:|---:|---:|
| Historic fixed reciprocal, 20 | 2.863 | 2.863 | 5.405 | 3.187 |
| Same five targets, eight new seeds, 80 | 4.130 | 4.130 | 6.286 | 5.445 |
| Nine disclosed targets, 36 | 3.961 | 3.961 | 5.739 | 4.285 |
| Fixed cognate, 20 | 6.794 | 6.794 | 6.792 | 5.914 |
| Native defaults, 5 completed | 2.372 | 2.372 | 2.701 | 2.576 |
| Historical resource allocation, 20 | 4.709 | 2.536 | 3.890 | 2.532 |

The five completed defaults include the historical official timeout and the original longer same-seed completion. The 20 historically calibrated budgets have different realized CPU costs. On the additional eight seeds, the research candidate beats production on seven seed means, and beats each upstream on one. It has both worse available poses and higher selection loss than upstream. For additional historical information read [the state and random-stream interventions](../optimizer_transition_audit/), [the independent search experiment](../rebaseline_search/), and [the frozen-coordinate scoring and assays](../score_transfer_audit/).

![Empirical cumulative distributions of Top-1 and published-pool Oracle on both distinct fixed-target seed strata](pose_distributions.png)

## Prospective receptor and seed pairs

Six deposited ligands and their receivers were registered before docking. Two fail the existing dry-receptor preparation rule: 3ZLR has an omitted nonwater atom 3.915 Å away; 4N1U has one 3.729 Å away. Neither was replaced. Each source originally had 96 target/query/receiver/seed cells scheduled, and 48 eligible cells were executed (192/384 across four sources). Each eligible cell published at least one pose. The constrained rigid-receptor cross reference transfers the experimental query coordinates into the receiver; only cognate cells have a directly measured complex. Both DPP4 directions align on 40 pocket Cα with RMSD 0.225 Å. The four-source source maps and submissions use no crystal pose for search initialization. Every published mode was independently read, mapped by stereochemical graph symmetry and measured without fitting the ligand. The largest discrepancy over 1,708 modes was 3.56e-15 Å.

| Cohort | Eligible/planned per source | Official / parent | Production | Research | Research P95 | Research Oracle / regret |
|---|---:|---:|---:|---:|---:|---:|
| BCL2L1 cognate | 8/16 | 11.720 | 10.739 | 11.643 | 14.620 | 10.702 / 0.941 |
| BCL2L1 reciprocal | 0/16 | — | — | — | — | — |
| NUDT1 cognate | 8/16 | 5.111 | 6.020 | 4.387 | 12.832 | 4.028 / 0.359 |
| NUDT1 reciprocal | 0/16 | — | — | — | — | — |
| DPP4 cognate | 16/16 | 7.417 | 8.716 | 7.454 | 11.816 | 5.222 / 2.231 |
| DPP4 reciprocal | 16/16 | 6.928 | 8.873 | 7.859 | 12.445 | 5.904 / 1.955 |

The DPP4 pair was new to this four-source experiment; 1X70 has historical use, 4N1U also has historical use, and BCL2L1 appeared in the fixed cognate panel. These are tests on additional prepared structures and seeds. Only one protein contributed an eligible reciprocal pair. All directions, ranks, quantiles, clocks, output files, argv and exclusions are in [external](external/). The first three official jobs generated output, then a collision between historical Python modules named run stopped the evaluator before it persisted timers. The three outputs and logs are preserved in preliminary.tar.xz. Separate preparation-time imports and fresh run paths resolved the collision. The launch counts and times in the tables describe the complete subsequent measurement. Deposit download and preparation summed to 19.703 CPU seconds and 70.072 job-wall seconds (peak 209224 KiB). Docking these 192 cells used 123.248 CPU seconds and 125.990 job-wall seconds (peak 743760 KiB). Jobs include reading, map generation and publication.

## The same-host CPU comparison

On both FABP4 directions, 4k–48k E/G per worker gave no CPU interval shared by all engines. The 48 measurements, 423 poses and excluded intervals are in [the first calibration](cost/). The [extension](COST_EXTENSION.md) then froze a separate, wider, adaptive, timing-only design and two previously unused confirmation seeds. It completed 132 native runs: 84 calibration and 48 confirmation, 1,182 published modes. The independently determined target was 1.366103 s for 2NNQ→3FR2 and 0.946755 s for 3FR2→2NNQ. Nominal official used 12000 per worker in both. Parent/production/research budgets were 55822/69401/77733 and 77026/129135/118329, respectively. All three replicate pools were identical within each arm and cell.

| Receiver direction and seed | Four-source CPU match | Official | Parent | Production | Research |
|---|---|---:|---:|---:|---:|
| 2NNQ→3FR2, 101113 | yes | 3.842 | 3.845 | 6.019 | 5.245 |
| 2NNQ→3FR2, 101117 | excluded; official repeat ratio 1.516 | 4.471 | 4.473 | 3.845 | 6.023 |
| 3FR2→2NNQ, 101113 | yes | 5.254 | 5.219 | 0.996 | 1.009 |
| 3FR2→2NNQ, 101117 | yes | 5.203 | 5.203 | 5.653 | 1.011 |

Three of four direction/seed cells met the frozen median and repeatability tolerances. The admissible measurements cover one target and unevenly represent the two directions. Each accepted comparison uses the entire CLI, including upstream's substantially different grid initialization. The initial calibration consumed 34.720 CPU and 35.480 job-wall seconds, and the extension 126.599 CPU and 129.966 job-wall seconds. See [individual receipts and independent coordinate checks](expanded_cost/), and [the four-source stage profile](profile/).

## Reproduce

Run from the repository root with Python 3.12, NumPy 2.3.5, SciPy, RDKit, xlrd and Gemmi/Meeko installed. Preparation additionally used RDKit 2025.9.3, Meeko 0.7.1, Gemmi 0.7.4, OpenMM 8.6.1, and PDBFixer 1.12.0. Native builds used GCC 14.2 and Boost 1.83. The historical [build entry point](../gate_cost/build.py) provides exact source-path remapping to reproduce the reference ELF hashes. The rebuilt candidate's --version/help/help_advanced matched its archived CLI identities. Each linked subexperiment documents its specific execution.

```sh
export OPENBLAS_NUM_THREADS=1 OPENMM_CPU_THREADS=1
python benchmarks/rebaseline_validation/verify.py
D=benchmarks/rebaseline_validation
# To re-run in new directories: BINS contains official/vina, parent/vina and stable/vina.
# CAND is the independent candidate binary. W is a fresh temporary directory.
python "$D/cost.py" run "$W/narrow" "$W/narrow_out" "$BINS" "$CAND"
python "$D/expand_cost.py" run "$W/extended" "$W/extended_out" "$BINS" "$CAND"
for t in BCL2L1 NUDT1 DPP4; do
  python "$D/external_panel.py" "$t" "$W/inputs/$t" prepare
  for arm in official parent stable candidate; do
    bin="$BINS/$arm/vina"
    if [ "$arm" = candidate ]; then bin="$CAND"; fi
    python "$D/external_panel.py" "$t" "$W/inputs/$t" run "$W/run/$t" "$arm" "$bin"
  done
  python "$D/external_panel.py" "$t" "$W/inputs/$t" collect "$W/run/$t" "$W/results/$t"
done
```

The [clean-checkout verification](clean_verification.json) records rebuilt binary identities and a second native execution of all 128 eligible DPP4 cells across four engines. To compare every non-timing field with the archive, including coordinates by output digest, stage counts, and scores, run in a fresh work directory.

```sh
python benchmarks/rebaseline_validation/repeat_external.py "$W/fresh-dpp4" "$BINS" "$CAND"
```
