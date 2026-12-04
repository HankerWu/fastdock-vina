# FastDock Vina Pro

[简体中文](README.md) · [100-target benchmark](docs/TARGET100.en.md) · [AD4 benchmark](docs/AD4.en.md) · [Implementation](docs/IMPLEMENTATION.en.md)

FastDock Vina Pro adds search, refinement and pose-ranking options to FastDock. [Pro protocols and experimental results](benchmarks/experimental_affinity/README.md) · [Pose benchmarks](benchmarks/diverse100/README.md)

[Score prepared receptor states](docs/RECEPTOR_ENSEMBLE.md) with separate budgets for static poses, two-state affinity scores, and the matched static-repeat control.

The main branch published the following performance comparison using FastDock `e9ba949`. FastDock is a CPU-optimized fork of AutoDock Vina. It supports the Vina, Vinardo and AutoDock4 (AD4) scoring functions. Across 100 distinct human proteins, the main-branch FastDock build achieved a **2.336× geometric mean speedup** over official Vina 1.2.7 (paired target-bootstrap 95% interval, 2.273–2.404). FastDock finished sooner on every target. The two engines wrote byte-identical PDBQT files on all 100.

| 100 targets, Vina scoring | Official Vina 1.2.7 | FastDock |
| --- | ---: | ---: |
| Sum of elapsed times | 1,315.32 s | 542.70 s |
| Sum of process CPU times | 4,542.63 s | 2,076.28 s |
| Median per-process peak RSS | 487.37 MiB | 24.24 MiB |

For each target, both engines used the same receptor, ligand, box and four CPU cores. Each ran eight search trajectories with seed 43. Timing covered input, grid construction, search, refinement and output. The geometric mean weights each target equally. The sum of elapsed times gives longer jobs more weight. The benchmark measures runtime and agreement between the two programs. [Per-target measurements](benchmarks/target100/results.csv) · [Inputs, statistics and reproduction](docs/TARGET100.en.md)

![Paired runtimes and speedups on 100 human targets](docs/figures/speedup-summary.png)

With AD4 scoring on six existing map sets and two seeds, FastDock achieved a **2.867×** geometric mean speedup. Both engines produced identical output files in all 12 comparisons. [AD4 measurements and protocol](docs/AD4.en.md)

## How FastDock reduces docking time

- **Build tables for the atom pairs the calculation uses.** Many pairs share the same interaction energy at a given separation. FastDock selects the type pairs present in the inputs and shares their lookup tables. Ordinary interactions use their scoring cutoff, while macrocycle closure terms retain their own range. Batch runs can reuse tables, grids and the spatial index for the same receptor. [Pair tables](src/lib/precalculate.h) · [Receptor grids](src/lib/cache.cpp)
- **Exploit spatial locality when building and reading grids.** Adjacent grid points see many of the same receptor atoms. FastDock finds each atom’s in-range segment along a row and reuses its distance along the other two axes. Threads populate separate layers of a large grid, preserving the order of atom contributions at each point. During search, trilinear interpolation reads eight corners from one base offset using grid strides. [Grid construction](src/lib/cache.cpp) · [Interpolation](src/lib/grid.cpp)
- **Reduce the work per local search step.** BFGS estimates a search direction from an inverse Hessian. Contiguous matrix columns allow SIMD updates across components while preserving the summation order within each component. During backtracking, the Armijo rule requires a sufficient decrease in energy. A conservative lower bound can rule out a trial before the engine evaluates it in full. Some intermediate trials need only energy, with forces computed later if the trial is retained. Every trial still counts toward the evaluation budget, and the last trial uses its actual energy. [BFGS and line search](src/lib/bfgs.h) · [Numerical conditions](docs/IMPLEMENTATION.en.md#numerical-behavior)
- **Share read-only data across trajectories.** Workers share the receptor, atom topology and pair lists. Each worker keeps its own coordinates and forces and reuses its buffers for the next trajectory. Child fragments use the transformed torsion-axis endpoints from their parents. When comparing poses, a partial sum of squared distances can rule out a nearest neighbor before all atoms have been visited. Seeds and result merging follow trajectory order. [Parallel search](src/lib/parallel_mc.cpp) · [Torsion tree](src/lib/tree.h) · [Pose comparisons](src/lib/coords.cpp)
- **Use charge and geometry in AD4.** Pairs with matching atom types and charges share tables. Torsion-tree distance bounds shorten intraligand tables where possible. At greater separations the engine evaluates the original formula. Electrostatic and desolvation maps on a shared lattice store both values together at each vertex. [AD4 maps](src/lib/ad4cache.cpp) · [AD4 benchmark](docs/AD4.en.md)

In the same 100-target run, FastDock built without link-time optimization (LTO) was **2.237×** faster than official Vina 1.2.7 in wall time. The default GCC build on Linux x86-64 enables LTO so the compiler can optimize across source files. On the same engine code, LTO added a further **1.044×** speedup, bringing the total to **2.336×**. All three builds wrote byte-identical PDBQT files for every target. [Per-target times without LTO](benchmarks/target100/lto-control.csv) · [Official and default build times](benchmarks/target100/results.csv)

## Build

You need Python 3.8+, a C++14 compiler (GCC or Clang) and the Boost development libraries. On Ubuntu or Debian, run

```bash
git clone --branch fastdock-vina-pro https://github.com/HankerWu/fastdock-vina.git
cd fastdock-vina
sudo apt-get install build-essential python3 libboost-all-dev
python3 tools/build.py --jobs 4
```

On macOS, install the Xcode Command Line Tools and use Homebrew for Boost.

```bash
brew install boost
python3 tools/build.py --boost-prefix "$(brew --prefix boost)" --jobs 4
```

The executable is `build/vina`. Add `--with-split` to build `vina_split`. The build keeps objects under `build/obj` for C++ regression checks. Use `--binary-only` with a new output directory for an executable-only build. GCC uses `--jobs` for LTO parallelism. Clang builds, targets other than Linux x86-64, and `vina_split` use the regular release flags. [Build script](tools/build.py)

## Run the 1IEP example

```bash
mkdir -p demo_out
./build/vina \
  --receptor examples/basic/1iep_receptor.pdbqt \
  --ligand examples/basic/1iep_ligand.pdbqt \
  --config examples/basic/1iep_receptor.box.txt \
  --scoring vina --cpu 4 --seed 43 \
  --exhaustiveness 8 --max_evals 0 --num_modes 3 \
  --out demo_out/1iep_out.pdbqt
```

The main-branch reference figure overlays the independently generated top-ranked poses of imatinib. Both engines scored this pose at **−13.198 kcal/mol** and wrote identical files containing three poses. [Example output](examples/basic/1iep_docked.pdbqt) · [Figure data and rendering](docs/FIGURES.en.md)

![Overlay of the top-ranked poses of imatinib in 1IEP](docs/figures/docking-overlay.png)

## Common operations

| Operation | CLI |
| --- | --- |
| Score a fixed pose | `--score_only` prints the energy terms. With one directly loaded receptor and ligand, omitting all six box parameters selects an automatic box. |
| Optimize a pose | `--local_only` refines and scores the input pose against the explicit receptor when available. Imported maps and `--no_refine` use the grid. For a single ligand, use `--autobox` to infer the box. |
| Global search | The default runs Monte Carlo search. With a receptor input, Vina and Vinardo use explicit receptor atoms for final refinement by default. Set the trajectory count with `--exhaustiveness` and thread count with `--cpu`. |
| Multiple ligands | `--ligand FILE...` docks ligands simultaneously. For separate outputs, use `--batch FILE... --dir DIR` with an existing directory. |
| Maps | Vina and Vinardo build maps from `--receptor` or import them with `--maps PREFIX`. AD4 uses `--maps` and requires electrostatic and desolvation layers. Add flexible residues with `--flex`. |
| Interaction cutoff | For direct receptor input, `--interaction_cutoff` sets the ordinary Vina/Vinardo cutoff in (0, 20] Å. The default is 8 Å. Map input and output use the default cutoff. |

Run `build/vina --help` or `--help_advanced` for all options. [Batch processing, maps, refinement and the C++ API](docs/IMPLEMENTATION.en.md)

## License and citation

FastDock is distributed under Apache License 2.0 and retains the AutoDock Vina copyright notices. For research use, cite the original Vina paper by Trott and Olson (2010) and the Vina 1.2.0 paper by Eberhardt and colleagues (2021). [License](LICENSE) · [Source and data credits](docs/PROVENANCE.en.md) · [Vina paper](https://doi.org/10.1002/jcc.21334) · [Vina 1.2.0 paper](https://doi.org/10.1021/acs.jcim.1c00203)
