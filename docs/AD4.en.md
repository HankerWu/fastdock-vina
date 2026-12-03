# FastDock AD4 release comparison

[简体中文](AD4.md) · [100-target Vina benchmark](TARGET100.en.md)

We compared official AutoDock Vina v1.2.7 directly with the FastDock release build that uses link-time optimization. All 24 full searches succeeded across six upstream map examples and two seeds. All 12 paired PDBQT files were byte-identical, and every top-score difference was 0.000 kcal/mol. [Paired timings, peak memory, scores, and file SHA-256 values](../benchmarks/target100/ad4.csv)

| Seed | Byte-identical pairs | Wall-time speedup | CPU-time speedup | Total wall time, official → FastDock (s) | Total CPU time, official → FastDock (s) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 42 | 6/6 | 2.958× | 2.956× | 207.309 → 73.598 | 207.028 → 73.594 |
| 43 | 6/6 | 2.778× | 2.774× | 190.052 → 70.864 | 189.598 → 70.795 |
| Both | 12/12 | 2.867× | 2.863× | 397.361 → 144.463 | 396.626 → 144.388 |

The speedups are equal-weight geometric means of the paired official-to-FastDock time ratios. FastDock used less wall and CPU time in all 12 pairs. Peak RSS ranged from 89,368 to 850,196 KiB for official Vina and from 23,480 to 76,944 KiB for FastDock. These results cover the listed inputs under single-threaded full search.

## Inputs

The maps and ligands come from the `example/` directory at AutoDock Vina commit `bb64e5e26b520569a86360d69248069b5e665b3f`. The ligand and flexible-residue files listed below are in the same directory as their map prefix. Map filenames follow `prefix.channel.map`, with `e` for electrostatics and `d` for desolvation. The maps encode the corresponding rigid receptor. [Upstream example files](https://github.com/forlilab/AutoDock-Vina/tree/bb64e5e26b520569a86360d69248069b5e665b3f/example)

| Case | Map prefix relative to `example/` | Ligand PDBQT | Flexible-residue PDBQT |
| --- | --- | --- | --- |
| 1IEP | `basic_docking/solution/1iep_receptor` | `1iep_ligand.pdbqt` | |
| 1FPU, flexible receptor | `flexible_docking/solution/1fpu_receptor_rigid` | `1iep_ligand.pdbqt` | `1fpu_receptor_flex.pdbqt` |
| 1S63, zinc-containing receptor | `docking_with_zinc_metalloproteins/solution/protein_tz` | `1s63_ligand.pdbqt` | |
| 1UW6, water sites | `hydrated_docking/solution/1uw6_receptor` | `1uw6_ligand.pdbqt` | |
| 5X72, two ligands | `mulitple_ligands_docking/solution/5x72_receptor` | `5x72_ligand_p59.pdbqt`, then `5x72_ligand_p69.pdbqt` | |
| BACE1, macrocycle | `docking_with_macrocycles/solution/BACE_1_receptor` | `BACE_1_ligand.pdbqt` | |

The 1IEP, 1FPU, and 5X72 maps use channels `A B Br C Cl F HD I N NA OA P S SA Si d e`. 1UW6 adds `W`. The channels for 1S63 are `A C Cl HD N NA OA d e`, and those for BACE1 are `A C HD N OA d e`.

## Builds and reproduction

The official reference was built from AutoDock Vina tag `v1.2.7`, commit `8eb40404f4f45608acb3b01427587ac049f27c1f`. Its executable SHA-256 is `eef47f027fc9cbd55178f01fab61c7cfddc2f0ed7792919253a972da0a3aa94b`. The tested FastDock release build uses GCC link-time optimization and has SHA-256 `f083b372c299952041b8d806eb7cb2a63b602c30445424a5815a18f4a987c406`. Both builds used GCC 11.4.0 and Boost 1.67. [Official release](https://github.com/forlilab/AutoDock-Vina/releases/tag/v1.2.7) · [Engine builds](TARGET100.en.md)

Each case ran with seeds 42 and 43, one thread, one search trajectory, and up to three output modes. The `--max_evals 0` setting used the engine's full search budget. Scoring weights, minimum RMSD, and energy range used their defaults. Each pair ran on the same core of an Intel Xeon Platinum 8362 Linux host. The second seed reversed the engine order. The CSV records the core and first engine for each pair. Measured wall time includes CLI startup, map loading, search, and output. Input staging happened before timing. CPU time sums user and system time, peak RSS is in KiB, and scores are in kcal/mol. [Raw paired measurements](../benchmarks/target100/ad4.csv)

The following Bash example reruns 1IEP. Set `VINA_BIN` to the engine executable and `VINA_EXAMPLES` to the cited checkout's `example/` directory. Use a separate output filename per engine, case, and seed. For 1FPU, add `--flex`. For 5X72, pass both files in the order shown after a single `--ligand`.

```bash
case_dir="$VINA_EXAMPLES/basic_docking/solution"
taskset -c 44 "$VINA_BIN" \
  --scoring ad4 --maps "$case_dir/1iep_receptor" \
  --ligand "$case_dir/1iep_ligand.pdbqt" \
  --cpu 1 --exhaustiveness 1 --max_evals 0 --num_modes 3 \
  --seed 42 --verbosity 0 --out 1iep_seed42_out.pdbqt
```
