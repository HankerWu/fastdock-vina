# Benchmarks and validation

[简体中文](BENCHMARKS.md) · [100-target Vina benchmark](TARGET100.en.md) · [AD4 map benchmark](AD4.en.md)

## Timing

Use the same receptor, ligand and box (or the same maps), scoring parameters, seed, CPU count, trajectory count and evaluation budget for each engine. Run the engines on the same physical cores for each target, and vary their order. Record source revisions and build flags. The Vina and AD4 reports give the settings and per-case measurements for each published comparison.

- End-to-end wall time covers process startup through final output. Report process CPU time and peak resident memory separately.
- `--max_evals 0` uses the full built-in search budget. A positive value limits evaluations per Monte Carlo trajectory and is checked between outer search steps. `--exhaustiveness` controls the number of trajectories, while `--cpu` sets available threads.
- For each pair divide the reference wall time by the FastDock wall time. The geometric mean weights targets equally. Summing elapsed times gives the total across individual invocations.

## Checking scores and coordinates

Verify that both runs succeeded, then compare the ranks, scores and coordinates for every output mode. A complete PDBQT byte comparison covers all records at the output precision. For unrounded results, compare hexadecimal floating-point output from the C++ API on the same inputs. [Numerical behavior](IMPLEMENTATION.en.md#numerical-behavior)

### CLI regressions

Build with `--with-split` from the repository root to check batch input, path collisions and splitting. [Build instructions](../README.en.md#build)

```bash
python3 benchmarks/check_pro_scoring.py build/vina
python3 benchmarks/check_batch_inputs.py build/vina
python3 benchmarks/check_map_output_paths.py build/vina
python3 benchmarks/check_split_output.py build/vina_split
```

With RDKit installed, run `python3 benchmarks/check_pro_scoring.py build/vina --prepare` to also check the full model, rescoring of the top pose and batch order independence. For byte comparisons with upstream Vina, use `--scoring vina`.

### C++ parity

Compile the same `check_upstream_parity.cpp` driver against each engine's headers and library objects. Exclude `main.o` and `split.o`. The default FastDock build leaves its objects in `build/obj/`. Use the matching compiler and libraries for each build. For GCC LTO objects, use the same GCC release and LTO option at link time (default `-flto=4` with four jobs). Driver modes `search` and `grid` use four trajectories and 12,000 evaluations. Mode `full` uses eight trajectories and the full budget. Mode `optimize_search` runs one local optimization step and then a single trajectory with 12,000 evaluations on the same engine, which can exercise macrocycle closure forces during refinement. [C++ driver](../benchmarks/check_upstream_parity.cpp) · [Source versions](PROVENANCE.en.md#version-identification)

Set `FASTDOCK_PARITY` and `VINA_PARITY` to the two driver executables. This Bash example compares the nonempty outputs from a budgeted 1IEP search.

```bash
args=(vina search 1 42 examples/basic/1iep_receptor.pdbqt ''
      examples/basic/1iep_ligand.pdbqt examples/basic/1iep_receptor.box.txt)
out=$(mktemp -d) &&
  "$FASTDOCK_PARITY" "${args[@]}" > "$out/fastdock.hex" &&
  "$VINA_PARITY" "${args[@]}" > "$out/vina.hex" &&
  test -s "$out/fastdock.hex" &&
  cmp "$out/fastdock.hex" "$out/vina.hex"
```

### FMA builds

The `grid_samples` mode evaluates 10,000 positions inside and outside a seeded synthetic map. It prints two energies and three gradient components per row in hexadecimal. With GCC 11.4 and `-mfma`, all five columns of the full driver agree bit for bit with and without LTO. Use the same driver source and matching build and link options for comparison. With LTO, linking the same official grid object into a driver that runs only the grid probe changes the low bits of the x or y gradient at 3,239 positions.

Full searches were compared against official develop revision `bb64e5e` on Linux x86-64 with GCC 11.4, Boost 1.67 and `-mfma`. For each LTO setting, 1IEP used seed 42 for one and eight Vina trajectories and one Vinardo trajectory. The 1UW6 AD4 case used seed 43 for one trajectory. All eight PDBQT pairs were byte-identical. With `-mfma -ffp-contract=off` and no LTO, the 1IEP Vina and 1UW6 AD4 single-trajectory full searches also matched. [Official comparison source](https://github.com/forlilab/AutoDock-Vina/tree/bb64e5e26b520569a86360d69248069b5e665b3f)

The zinc case (1S63) and flexible receptor case (1FPU) used their upstream example AD4 maps, one CPU, one trajectory and seed 42. Full and `--max_evals 12000` searches across the two LTO settings produced eight byte-identical PDBQT pairs. Both capped searches also matched with `-mfma -ffp-contract=off` and no LTO.
