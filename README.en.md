# FastDock Vina Pro

[简体中文](README.md) · [Build](#build) · [First docking run](#first-docking-run) · [Pose selection](#late-pose-selection) · [Benchmarks](#benchmarks) · [FastDock main](https://github.com/HankerWu/fastdock-vina/tree/main)

FastDock Vina Pro is a CPU docking tool based on [AutoDock Vina](https://github.com/forlilab/AutoDock-Vina). Give it a prepared protein, a ligand and a search box to get binding poses ranked by predicted affinity.

The `fastdock-vina-pro` branch lets you study search, pose selection and scoring separately. For example, if a pose close to the crystal structure ranks second, you can rescore it at fixed coordinates or change when the engine filters candidates for final refinement.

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
  --scoring vina --cpu 4 --seed 43 \
  --exhaustiveness 8 --num_modes 3 \
  --out demo_out/1iep_out.pdbqt
grep 'REMARK VINA RESULT' demo_out/1iep_out.pdbqt
```

Each `MODEL` in `demo_out/1iep_out.pdbqt` contains one pose. The three numbers after `REMARK VINA RESULT` give the predicted affinity in kcal/mol and the lower and upper RMSD bounds in Å relative to the top-ranked pose. Lower scores are more favorable under the same scoring settings. The first pose has zero RMSD because it is compared with itself. Measuring accuracy against a crystal structure requires a separate comparison.

For your own system, replace the two PDBQT files and set `center_x/y/z` and `size_x/y/z` in a [box file](examples/basic/1iep_receptor.box.txt). Specify the center and side lengths in Å in the receptor coordinate frame.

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

The [public benchmarks and CLI checks](docs/BENCHMARKS.en.md) describe the inputs, builds and reproduction steps. When comparing [Target100](docs/TARGET100.en.md) timings, record the revision, compiler flags and thread count and use identical search parameters. The main-branch timings and the [1IEP overlay](docs/FIGURES.en.md) apply to the builds in those reports.

To compare late pose selection across two Pro revisions, build them with the same toolchain and run `python3 benchmarks/check_late_pose_selection.py build/vina /path/to/baseline/vina`. This check uses the bundled 1IEP example.

## Contributing

Bug reports and improvements are welcome. Include the Git revision (`git rev-parse --short HEAD`), compiler and build flags, a minimal example you can share, the full command and the expected and observed outputs. `vina --version` reports the upstream version.

## License and citation

FastDock Vina Pro uses the [Apache License 2.0](LICENSE) and retains the AutoDock Vina copyright notices. For research use, cite [Trott and Olson (2010)](https://doi.org/10.1002/jcc.21334) and [Eberhardt et al. (2021)](https://doi.org/10.1021/acs.jcim.1c00203) and specify the FastDock revision. See [source and data credits](docs/PROVENANCE.en.md).
