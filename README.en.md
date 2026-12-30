# FastDock Vina Pro

[简体中文](README.md) · [Build](#build) · [First docking run](#first-docking-run) · [Pose selection](#late-pose-selection) · [Benchmarks](#benchmarks) · [FastDock main](https://github.com/HankerWu/fastdock-vina/tree/main)

FastDock Vina Pro is a CPU docking tool based on [AutoDock Vina](https://github.com/forlilab/AutoDock-Vina). Supply a prepared receptor, ligand and search box to predict binding poses and obtain a physical score for ranking ligands.

The `fastdock-vina-pro` branch separates search, pose selection and scoring. You can change which candidates enter refinement or rescore poses from main without repeating the search. On [three public benchmarks](#benchmarks), Pro rescoring improved ligand ranking in 28 of 30 series.

## Build

You need Python 3.8+, a C++14 compiler (GCC or Clang) and the Boost development libraries. On Debian or Ubuntu, install the prerequisites with `sudo apt-get install git build-essential python3 libboost-all-dev`.

```bash
git clone --branch fastdock-vina-pro --single-branch https://github.com/HankerWu/fastdock-vina.git
cd fastdock-vina
python3 tools/build.py --jobs 4
./build/vina --help_advanced
```

On macOS, install the Xcode Command Line Tools, run `brew install boost` and add `--boost-prefix "$(brew --prefix boost)"` to the build command. The [build script](tools/build.py) also accepts `--with-split` to build `vina_split` and `--no-lto` to disable link-time optimization.

## First docking run

The [1IEP example](examples/basic/) includes a prepared receptor, a ligand and a search box. Run this command from the repository root to search with four CPU threads and write up to three poses.

```bash
mkdir -p demo_out
./build/vina \
  --receptor examples/basic/1iep_receptor.pdbqt \
  --ligand examples/basic/1iep_ligand.pdbqt \
  --config examples/basic/1iep_receptor.box.txt \
  --cpu 4 --seed 43 \
  --exhaustiveness 8 --num_modes 3 \
  --out demo_out/1iep_out.pdbqt
grep -E 'REMARK (FASTDOCK SCORE|VINA RESULT)' demo_out/1iep_out.pdbqt
```

Each `MODEL` in `demo_out/1iep_out.pdbqt` contains one pose. The three numbers after `REMARK VINA RESULT` give the predicted affinity in kcal/mol and the lower and upper RMSD bounds in Å relative to the top-ranked pose. Lower scores are more favorable under the same scoring settings. The first pose has zero RMSD because it is compared with itself. Measuring accuracy against a crystal structure requires a separate comparison.

For your own system, replace the two PDBQT files and set `center_x/y/z` and `size_x/y/z` in a [box file](examples/basic/1iep_receptor.box.txt). Specify the center and side lengths in Å in the receptor coordinate frame.

### Rank ligands with Pro

The default `--scoring auto` preserves Vina search, refinement and pose order. It computes one independent physical ranking score per ligand using the top pose. Read `REMARK FASTDOCK SCORE:` in the first `MODEL` or `FASTDOCK SCORE:` in the terminal. Lower values are more favorable under the same settings. Use this field to rank ligands. `REMARK VINA RESULT` still reports the original Vina result for each pose. The Pro score is uncalibrated for binding free energy.

| Ligand input | Automatic scoring |
| --- | --- |
| Plain PDBQT | `B_core` uses receptor probes, ligand geometry, atomic interactions and residue contacts. |
| PDBQT with Pro parameters | `B_donor` adds torsional preferences and a correction for neutral carboxylic acid donors. |

**Use the same score throughout a library.** For the full model, prepare each Meeko ligand once with Python 3.10+ and RDKit. The input needs SMILES and atom mapping records. Use a new output filename. The C++ docking and scoring executable runs without Python, RDKit or neural networks. Set `--scoring pro` to reject missing parameters.

```bash
mkdir -p demo_out
python3 tools/prepare_pro_ligand.py examples/basic/1iep_ligand.pdbqt demo_out/1iep_pro.pdbqt
./build/vina \
  --receptor examples/basic/1iep_receptor.pdbqt \
  --ligand demo_out/1iep_pro.pdbqt \
  --config examples/basic/1iep_receptor.box.txt \
  --scoring pro --cpu 4 --seed 43 --exhaustiveness 8 --num_modes 3 \
  --out demo_out/1iep_pro_out.pdbqt
grep 'REMARK FASTDOCK SCORE' demo_out/1iep_pro_out.pdbqt
```

Pro supports an explicit search box, a rigid receptor and one ligand per run with native Vina settings, including `--batch`, `--local_only` and `--score_only`. When rescoring, pass the original prepared ligand and `--pose_coordinates` to preserve the reference conformation. Keep the box center fixed. Use `--scoring vina` for the original output. Flexible receptors, imported maps, automatic boxes and late pose selection retain their existing scoring behavior.

### Late pose selection

The default `--pose_selection native` merges candidates across search trajectories using grid energies. For Vina docking with one ligand and an explicit rigid receptor, `late` first evaluates each candidate against the receptor atoms. It adds the ligand's internal energy and uses the resulting score and the distances between poses to select candidates for refinement.

Keep the seed, trajectory count and output limit fixed and write the second run to a separate file.

```bash
mkdir -p demo_out
./build/vina \
  --receptor examples/basic/1iep_receptor.pdbqt \
  --ligand examples/basic/1iep_ligand.pdbqt \
  --config examples/basic/1iep_receptor.box.txt \
  --scoring vina --cpu 4 --seed 43 \
  --exhaustiveness 8 --num_modes 3 \
  --pose_selection late \
  --out demo_out/1iep_late.pdbqt
grep 'REMARK VINA RESULT' demo_out/1iep_late.pdbqt
```

Look for `Late pose selection` in the terminal. The engine reports how many candidates the trajectories saved (`saved`), how many entered refinement (`refine`), the number of refinement calls including retries (`refinement_calls`) and how many poses survived filtering (`retained`). To allow more candidates into refinement, add `--refine_candidates 9`. This raises the compute budget while keeping the output limit at three poses.

## Common tasks

| Task | Usage |
| --- | --- |
| Score an existing pose | Use `--score_only` to keep coordinates fixed. For several poses of the same ligand, [`--pose_coordinates`](docs/FIXED_POSE_TOPOLOGY.md) preserves the prepared topology. |
| Keep candidates during search | For a single ligand and rigid receptor, use [`--pose_selection late --trajectory_archive accepted`](docs/TRAJECTORY_ARCHIVE.md). |
| Refine a pose | Use `--local_only` to optimize the input coordinates without a global search. |
| Dock a library | Replace `--ligand` and `--out` with `--batch FILE... --dir DIR`. Create the output directory first. Passing several files to `--ligand` docks the ligands simultaneously. |
| Switch scoring functions | Vina and Vinardo can read a receptor directly. For [AutoDock4](docs/AD4.en.md), use `--scoring ad4 --maps PREFIX` with precomputed maps. |

<details>
<summary>Flexible receptors and refinement options</summary>

### Fixed anchors in flexible residues

Supply non-overlapping rigid and flexible parts of the same receptor with `--receptor` and `--flex`. The fixed anchor atoms in the flexible file, typically Cα and Cβ, stay in place and contribute to explicit ligand interactions in Vina and Vinardo.

### Armijo backtracking in final refinement

For single-ligand Vina docking with a rigid receptor, `--refinement_optimizer armijo` changes the line search in final refinement. The `--refinement_optimizer geometry` setting also adjusts rotation and torsion steps based on heavy-atom displacement.

</details>

## Benchmarks

### Ligand ranking with Pro and main

On the three public benchmarks used in [Table 1 of the DrugLens paper](https://arxiv.org/html/2612.14272v1#S5), **rescoring the same top poses from main with Pro’s `B_core` raised mean Spearman ρ from 0.077 to 0.300**. Rankings improved in 28 of 30 series and declined in two.

The top pose is the first pose in each docking output. Counts in parentheses are ligand entries. Higher Spearman ρ means better agreement with experimental binding free energies. We calculated ρ within each series for each seed, averaged the two correlations, then weighted each series equally.

| Top pose from | Ranking score | JACS (199) | Merck (262) | Hermite (107) | 30 series (568) |
| --- | --- | ---: | ---: | ---: | ---: |
| main | Vina | −0.025 | −0.041 | 0.202 | 0.077 |
| main | Pro `B_core` | 0.203 | 0.206 | 0.409 | **0.300** |
| main | Pro `B_donor` | 0.184 | 0.201 | 0.406 | 0.292 |
| Pro | Vina | −0.058 | 0.041 | 0.025 | 0.007 |
| Pro | Pro `B_core` | 0.162 | 0.245 | 0.218 | 0.210 |
| Pro | Pro `B_donor` | 0.157 | 0.243 | 0.235 | 0.216 |

**The effect of search varied by dataset.** With `B_core` held fixed, Pro search gave better rankings on Merck and main did better on JACS and Hermite. These runs used a small search budget and each branch’s default pose selection. This ranking test does not measure agreement with crystal poses or evaluate `--pose_selection late`.

<details>
<summary>Data, settings and uncertainty</summary>

- We used data from [Uni-FEP](https://github.com/dptech-corp/Uni-FEP-Benchmarks/tree/433cfa9e7c49cbc58b668270aad63068c5d950c6) and matched Merck’s SYK and TNKS2 to an [earlier public release](https://github.com/MCompChem/fep-benchmark/tree/baecc5f46730e95e36bd5ff0930f8a3cc717ba35), retaining 44 and 27 entries respectively. The three benchmarks contain 8, 8 and 14 series. Counts per target match [DrugLens Appendix G](https://arxiv.org/html/2612.14272v1#A7). We could not verify every ligand identity against the paper. These are local FastDock measurements on data used during development.
- For **search**, we ran [main 19707a0](https://github.com/HankerWu/fastdock-vina/commit/19707a03b79ff93741660b7a28be786354ca8981) and [Pro 56cc33d](https://github.com/HankerWu/fastdock-vina/commit/56cc33d765dfabf754829b745f7b1294d9a7a94b) as static Linux x86-64 builds with GCC 13.3, Boost 1.83, C++14 and no LTO. Main used Ubuntu GCC and Pro used conda-forge GCC. Both branches used identical receptor and ligand inputs. The search box was a 30 Å cube centered on the reference ligand’s heavy-atom centroid. We ran each entry once per seed (`73191`, `86417`) with `--cpu 1 --exhaustiveness 1 --max_evals 1000 --num_modes 9`.
- We read the **Vina score** from `REMARK VINA RESULT` in the first `MODEL` of each run. To rescore main’s top pose in Pro, save the first complete model as `first.pdbqt` and pass the original prepared ligand with `--score_only --pose_coordinates first.pdbqt`. We kept the center fixed and widened the box to 60 Å to accommodate poses outside the search box. Plain and annotated ligands give `B_core` and `B_donor`, respectively. We retained all 1,136 runs per branch, including extreme values.
- We estimated **95% intervals** from 10,000 paired bootstrap samples of the 30 series (seed `43`). Relative to native scores from main, switching to `B_core` on the same poses increased ρ by 0.223 (+0.151 to +0.295). Switching both search and scoring to Pro with `B_core` changed ρ by +0.133 (−0.032 to +0.290). The interval includes a possible decline.
- **How the seeds are combined matters.** Averaging the two scores per ligand before ranking gives mean ρ of 0.127 for native main, 0.314 for main poses with `B_core` and 0.130 for Pro poses with `B_core`.

</details>

### Timing and regression checks

The [public benchmarks and CLI checks](docs/BENCHMARKS.en.md) describe the inputs, builds and reproduction steps. When comparing [Target100](docs/TARGET100.en.md) timings, record the revision, compiler flags and thread count and use identical search parameters. The main-branch timings and the [1IEP overlay](docs/FIGURES.en.md) apply to the builds in those reports.

To compare late pose selection across two Pro revisions, build them with the same toolchain and run `python3 benchmarks/check_late_pose_selection.py build/vina /path/to/baseline/vina`. This check uses the bundled 1IEP example.

## Contributing

Bug reports and improvements are welcome. Include the Git revision (`git rev-parse --short HEAD`), compiler and build flags, a minimal example you can share, the full command and the expected and observed outputs. `vina --version` reports the upstream version.

## License and citation

FastDock Vina Pro uses the [Apache License 2.0](LICENSE) and retains the AutoDock Vina copyright notices. For research use, cite [Trott and Olson (2010)](https://doi.org/10.1002/jcc.21334) and [Eberhardt et al. (2021)](https://doi.org/10.1021/acs.jcim.1c00203) and specify the FastDock revision. See [source and data credits](docs/PROVENANCE.en.md).
