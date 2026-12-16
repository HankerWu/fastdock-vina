# Implementation and numerical behavior

[简体中文](IMPLEMENTATION.md)

## From inputs to poses

| Stage | Implementation |
| --- | --- |
| Command line and batch inputs | Parse arguments and configuration, dispatch single, simultaneous and batch ligand jobs, and guard against input/output path collisions. [CLI](../src/main/main.cpp) · [Paths](../src/lib/file.h) |
| PDBQT and splitting | Parse ligand, receptor and flexible residues, including rigid fragments and torsion trees. The standalone split tool writes individual poses. [Parser](../src/lib/parse_pdbqt.cpp) · [Splitter](../src/split/split.cpp) |
| Scoring and output | The C++ interface owns the receptor, ligands, maps and search results and writes scores and poses. [Interface](../src/lib/vina.h) · [Implementation](../src/lib/vina.cpp) |
| Receptors and maps | Load or build layers by atom type. Grid construction and explicit scoring share the receptor spatial index. Adjacent grid points reuse candidate atoms while retaining their original accumulation order. [Vina/Vinardo maps](../src/lib/cache.cpp) · [AD4 maps](../src/lib/ad4cache.cpp) · [Explicit receptor](../src/lib/non_cache.cpp) |
| Intramolecular scoring | Model copies share read-only topology and pair lists. AD4 tables account for type and charge. Torsion geometry can limit the distance range needed for intraligand pairs. [Model](../src/lib/model.h) · [Pair tables](../src/lib/precalculate.h) |
| Search | Assign a seed to each trajectory. Each worker reuses its model and optimization buffers. Results merge in trajectory order. [Workers](../src/lib/parallel_mc.cpp) · [Monte Carlo](../src/lib/monte_carlo.cpp) · [Local optimizer](../src/lib/quasi_newton.cpp) |

## Numerical behavior

When building explicit receptor tables, FastDock copies the sampled energies and derivatives for XS pairs with equal optimal distances under both Vina and Vinardo and identical hydrophobic, hydrogen-bond and ring-closure flags. Each pair owns its table. The lookup used to find equivalent pairs lasts for one build call.

PDBQT coordinates and charges in plain decimal notation share the map reader’s decimal conversion. The parser tries this path with the classic C++ locale, double precision and round-to-nearest, with fast math disabled. It requires a full field match. Boost still handles other forms, including exponent notation.

The engine uses double precision. The BFGS line search tests the difference between the trial and starting energies against a strict Armijo threshold. Native BFGS rejects equality. Strict Armijo refinement accepts equality at the sufficient-decrease threshold only for a finite downhill step. A failed line search restores the accepted pose. For grid-based optimization with Vina, Vinardo or AD4, conservative grid and pair-energy bounds can establish rejection early. Once an energy-only trial has its actual grid energy, the optimizer can apply the pair bound again. The final trial uses the actual energy, and every trial counts toward the evaluation budget. [Line search](../src/lib/bfgs.h) · [Trial evaluation](../src/lib/quasi_newton.cpp)

Bound and score terms accumulate in the same order. Early rejection requires a supported x86-64 build, round-to-nearest and gradual underflow. The compile-time checks exclude FMA, fast-math, finite-only assumptions and excess expression precision. When bounds are unavailable, evaluation continues normally. AD4 combines the atom-type, electrostatic and desolvation channels using the charge and its absolute value at each vertex. Pro interpolates that field and applies one energy cap and one boundary penalty per atom. [Floating-point guards](../src/lib/trial_bounds.h) · [AD4 interpolation](../src/lib/ad4cache.cpp)

Builds targeting FMA use upstream's scalar interpolation expressions and squared-distance formula for populating Vina and Vinardo maps. Local optimization preserves the scalar dot product and rounding points in the inverse Hessian update. Pro also uses its combined signed AD4 field for derivatives on FMA builds. When building AD4 pair tables, it orders the two atom type and charge combinations by first occurrence in the model, which preserves the solvation term's rounding. For a given atom type, both signs of zero charge share the first representative. Compiler options still control whether multiplication and addition fuse. [Interpolation](../src/lib/grid.cpp) · [Map population](../src/lib/cache.cpp) · [Pair tables](../src/lib/precalculate.h) · [Local optimization](../src/lib/bfgs.h) · [Build comparisons](BENCHMARKS.en.md#main-branch-fma-build-comparisons)

When a retained grid-search trial needs a gradient, the optimizer can compute the forces at that point. If a macrocycle with closure pairs undergoes local optimization followed by explicit receptor refinement in the same engine, the optimizer preserves the timing of the closure forces. [Optimizer](../src/lib/quasi_newton.cpp) · [Numerical checks](BENCHMARKS.en.md)

## CLI and API details

- Batch runs reuse the receptor index, box and grids. A ligand that cannot be opened or parsed is reported individually. A batch with an invalid ligand can continue with valid inputs. An empty batch or a batch with no loadable ligands fails.
- For single-system receptor input, `--score_only` infers a box when all six box fields are omitted. Use `--autobox` explicitly for `--local_only`. `--no_refine` selects grid scoring. Pro uses the explicit receptor for both local refinement and the default unbound reference when available. Imported maps and `--no_refine` use the grid.
- With `--maps`, multi-item batches can load needed layers on first use with `--load_needed_maps`. Layers must be finite and on a compatible grid. A missing or corrupt required layer stops the batch. Earlier outputs remain available. Map export with `--write_maps` needs an even voxel count per axis. `--force_even_voxels` rounds odd counts up. Export and on-demand import cannot be requested together.
- Set scoring weights and the interaction cutoff before loading ligands or preparing maps. A C++ progress callback receives notifications at `verbosity=0`. A callback exception stops other workers at their next progress check and propagates to the caller. [C++ API](../src/lib/vina.h)
