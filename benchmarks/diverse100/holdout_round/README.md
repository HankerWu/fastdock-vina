# Prospective SGLT2 validation, zinc-site inhibitor series and unopened FOLR1

本页保留当时的冻结记录。FOLR1 4LRH 已在后续四源实验开启，今后属于已揭盲结构。第一次运行的结果、同测定直接 ITC、骨架交叉检查见[新实验](../../research_rebuild/)。


Five new human holo structures passed preparation across three of the four registered accessions. The search returned 28 candidate entries. Three PDB-format downloads returned HTTP 404. All attempts through the two-holo stopping rule are in preparation_status. The 100 old targets, including the former nine holdouts, are exposed. A text/filename search for the four accessions, aliases, gene symbols and all of their PDBe-mapped PDB identifiers found no benchmark hits at the locked pre-extension revision 44e5d89. The check covers the tracked benchmark/document text, excludes binary archive contents and cannot establish the absence of unpublished work. The follow-up scan added filenames and underscore-delimited identifiers and also returned zero hits.

|Target|Holo coordinates|Decision|
|---|---|---|
|SLC5A2|8HEZ (dapagliflozin), 8HB0 (TA1887)|The integral membrane sodium/glucose transporter is now exposed. Two cognate and two cross cases were opened after the outcome-neutral split and input freeze.|
|FOLR1|4LRH (folic acid)|The GPI-anchored folate receptor stays unopened. Frozen coordinates, source and external ITC labels are available. Zero candidate predictions were made. The isolated structural ligand is the 4LRH folate; the newly recorded antifolate labels require their own scaffold check before an affinity-holdout claim.|
|FOLH1|3D7H (DCIBzL), 3BI1 (transition-state analog)|Both receptors retain the deposited binuclear zinc site. The Murcko scaffold of 3D7H is also present in the exposed data, so this is an assay expansion.|
|ARG1|0 of 8 candidates|No holo input passed the original ligand/pocket tests. Seven failed the organic noncovalent ligand rule; one had a proximal sulfate. No exposure through candidate runs.|

Each new target was compared to the 135 former roster targets, including all 100 exposed targets. The 135 sequence and Pfam comparisons per target and 117 available pocket comparisons for each new holo-bearing target are in isolation_pairs.csv. The greatest SLC5A2/FOLR1 pocket similarities were 0.545/0.365, and maximum sequence match fractions were 0.195/0.199. Neither had a shared annotated Pfam or identical captured scaffold. Eighteen previous roster members lack a prepared reference pocket. Unpublished data, older ligands not represented in these profiles and other measures of pocket similarity remain outside this isolation test.

## Frozen SLC5A2 predictions

All 88 planned native runs completed. The four dry cases and the same four with waters are independent tasks only in the sense of distinct computational inputs. There are two deposited ligand structures from one protein. In each column below, four tasks receive equal weight. The more flexible cross and the cognate comparisons are identifiable in the cell table. A target-block interval across families is unavailable.

|Configuration|Dry Top-1 Å|Dry Oracle Å|Wet Top-1 Å|Wet Oracle Å|
|---|---:|---:|---:|---:|
|Official / original FastDock|3.875|2.932|3.892|3.322|
|Production|2.476|1.485|2.534|2.199|
|Before BFGS correction|3.099|2.861|3.892|3.322|
|After BFGS correction|2.609|2.609|3.800|2.813|
|Differential evolution|1.222|1.222|1.808|1.026|
|Timed blind restart|1.221|1.221|1.809|1.029|
|Persistent exploration|1.200|1.200|1.834|1.278|

The preregistered BFGS structural prediction failed: the child improved mean dry Top-1 by 0.490 Å. The three search configurations all improved dry Oracle relative to production on this family, also at common K. Available K across all engines varied from 6 to 9 in the dry comparisons and from 4 to 8 in the wet comparisons. Explicit fixed waters failed to improve production Top-1. The water arms add the three (8HB0) or two (8HEZ) full-occupancy deposited waters neighboring the cognate ligand as fixed acceptor-only oxygen sites. Ligand-conditioned water positions and rigid receptor preparation do not model water exchange, hydrogen orientations or a membrane environment. Absolute errors, ranked coordinates, hard clashes, CPU/wall time, peak RSS, and reported counters are included in structure_results and structure_raw. The upstream ELFs do not print E/G counters. Hash-matched observer replays independently certified their three stage counts for every case. [Complete work accounting](../followup_work/README.md)

## FOLH1 with modeled carboxylate dianions

The ChEMBL 37 extraction provided 18 measurements from two assays. Wang, Byun and colleagues measured inhibition of human GCPII at the catalytic site. Table 1 gives compound-specific means and 95% intervals based on at least three experiments. Among the 12 selected Ki values, CHEMBL593079 has unspecified stereochemistry; the 11 fully specified compounds have values from 11 to 795 nM. Both carboxyl groups were modeled as ionized, with the original ChEMBL structures retained for audit. This choice yields formal charge −2 on all eleven ligand graphs. The paper's active-site structures support using the DCIBzL-bound human GCPII 3D7H receiver. Exact pH, temperature and ionic strength were not verified for these Ki measurements. The reported gaps use RT at a fixed 298.15 K as the parent benchmark's conversion convention. Vina's score and the input formal charge do not establish a quantitative free energy.

The original authors describe a fluorescence-based NAALADase activity assay and cite Chen et al. The cited fluorescence procedure used LNCaP extracts, 4 μM NAAG and an Amplex Red glutamate readout. ChEMBL describes the present assay as inhibition of cloned human GCPII. The source does not resolve the protein preparation for this particular analogue series. The 37 °C, pH 7.4 protocol and radiolabeled 30 nM substrate in the cited article describe its separate radiometric assay; copying them onto these Ki rows would overstate what was measured. The literature table has 20 DCIBzL analogues, of which 12 map to the frozen ChEMBL series, 11 passed admission and eight additional literature-only rows have no corresponding run in this series. The table below uses only the 11 admitted compounds. The preregistration names coauthor Byun; the first author is Haofan Wang. [Full 20-analogue reconciliation](assay/published_analogues.csv) · [Wang et al., Table 1 and assay citation](https://pmc.ncbi.nlm.nih.gov/articles/PMC2818328/) · [Chen et al., two distinct NAALADase procedures](https://pmc.ncbi.nlm.nih.gov/articles/PMC2631656/)

|Configuration|Correct / 38 ≥3-fold pairs|Spearman ρ|Kendall τ-b|Mean absolute pair-gap error, kcal/mol|
|---|---:|---:|---:|---:|
|Official / FastDock / early / smooth-off|15|−0.109|−0.055|4.413|
|Stable Pro|12|−0.200|−0.164|1.712|
|Smooth-on|19|−0.009|−0.018|3.969|
|Before BFGS correction|16|−0.045|−0.018|3.867|
|After BFGS correction|13|−0.427|−0.273|1.667|
|Differential evolution|19|0.073|0.055|1.338|
|Timed blind restart|19|0.073|0.055|1.337|
|Persistent exploration|20|0.182|0.127|1.323|

The BFGS preregistered directional improvement failed, even as the absolute magnitude error across 55 pairs contracted. Of the 38 at least threefold separated pairs, 36 also have disjoint reported 95% intervals. The BFGS comparison changes from 15 to 13 correct there; the two individual seeds gave 17/38 and 10/38 for e7031e9 versus 9/38 and 14/38 for 2326430. Eleven molecules share one site and one assay, leaving no between-target confidence interval for this extension. Pairs sharing compounds are dependent. For each configuration the release includes both scores from both seeds across compounds, selected median scores as signed pair differences, full pose pools, logs and per-process resource usage. All 242 planned jobs completed.

The additional six Kd labels (CHEMBL1020695) involve LNCaP cell-surface binding in Tris-buffered saline, including multivalent compounds. They are retained with their measurement context and excluded from the single-site native comparison. The label sources and selection snapshot are in assay/source_responses.tar.xz. [GCPII Ki measurements, Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC2818328/) · [Cell-surface avidity measurements](https://pmc.ncbi.nlm.nih.gov/articles/PMC2628416/)

## FOLR1 ITC and apo screening

The independent source assay/folr1_itc.csv retains eight human FRα Kd/SD observations from Wibowo et al. Table 1, with four ligands measured at each pH. The authors used recombinant soluble receptor, NanoITC, 20 mM sodium citrate phosphate, and 100 mM NaCl at pH 6.5 or 7.4. The high-affinity folate measurement at pH 7.4 used MTX competition and is kept separate from the three direct-titration values. The four pH 6.5 observations form a separate series. The temperature was not verified. These data have not been used to score an algorithm. [Original ITC measurements and methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3780903/)

The substrate-free inward-facing SGLT2 9KKW is experimentally distinct from the inhibitor-bound states. Both projected ligands clash with receptor heavy atoms within 2.05 Å and fail the unchanged apo preparation gate. Three deposited low-pH FOLR1 apo receivers (4KM6/4KM7/4KMX) each fail the original pocket Cα RMSD ≤2.5 Å criterion against 4LRH. This gives zero accepted apo projections out of five. The apo failures were retained in apo_screen.json; they reflect incompatibility of the projected reference and provide no candidate docking score. [SGLT2 substrate-free deposit](https://www.rcsb.org/structure/9KKW) · [Folate receptor acidic apo structures](https://pmc.ncbi.nlm.nih.gov/articles/PMC3780903/)

## Reproduce

From the repository root run the following. The first command restores and checks the full native archives and recomputes all published tables, including common K, seed-level pair directions and experimental interval filters. It requires the same Python chemistry/scientific stack as the original Diverse100 replay.

```bash
H=benchmarks/diverse100/holdout_round
python "$H/replay.py" --work /tmp/holdout-replay
python "$H/isolate.py" /tmp/holdout-isolation --profiles "$H/isolation_profiles.json.gz"
cmp /tmp/holdout-isolation/isolation_pairs.csv "$H/isolation_pairs.csv"
tar -xJf "$H/structure_sources.tar.xz" -C "$(mktemp -d)" # PDBe, PDB, UniProt and CCD snapshots
```

To rerun native jobs, set BINS to the binary registry path from build_versions.py. Reusing the replay's extracted input directory is safe. Running only run_validation.py leaves the FOLR1 reserve untouched. For the assay, the parent panel tool verifies the signed inputs, protocols and ELFs on entry.

```bash
python "$H/run_validation.py" --data /tmp/holdout-replay/data --out /tmp/holdout-validation --bins "$BINS"
P=benchmarks/diverse100/affinity/new_panel/panel.py
python "$P" run --panel "$H/assay" --data /tmp/folh1-inputs --out /tmp/folh1-core --bins "$BINS" --jobs 1
python "$P" run --history --panel "$H/assay" --data /tmp/folh1-history-inputs --out /tmp/folh1-history --bins "$BINS" --jobs 1
```

To repeat the full acquisition/curation, extract structure_sources.tar.xz as CACHE. Use acquire.py with --depth 8 and --roster "$H/roster.tsv", then prepare.py, families.py and build_structures.py with those fresh inputs. isolate.py accepts --old and --new complete preparation directories and --families for the new accessions, or the compact profile snapshot. exposure.py takes the repository path, CACHE and an output directory. apo_screen.py accepts CACHE, the new prepared data directory and an output directory. The assay collection script takes --cache and --output; unpack assay/source_responses.tar.xz as its offline API-response cache. Every matched activity ID and ChEMBL concentration is retained. Independently resolved PDB files can differ after a deposition revision; use the archived compressed bytes to reproduce the recorded hashes.
