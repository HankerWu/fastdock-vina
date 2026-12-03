# Figures and reproduction

[中文](FIGURES.md)

## Wall-clock speedup

![Paired wall times and speedups across 100 targets](figures/speedup-summary.png)

The independent seed-43 benchmark compares AutoDock Vina 1.2.7 with the current FastDock default on 100 distinct human proteins. Both engines use Vina scoring, four threads, eight trajectories and the full search budget. Each point on the left pairs the two wall times for one target. The horizontal axis is AutoDock Vina and the vertical axis is FastDock. The axes share a log scale, and the diagonal marks equal time. The right panel ranks the same targets by AutoDock Vina wall time divided by FastDock wall time. The solid line marks the equal-weight geometric mean of 2.336×, and the shaded band marks the 95% paired bootstrap interval of 2.273–2.404×. [Paired data](../benchmarks/target100/results.csv) · [Benchmark and interval calculation](TARGET100.en.md) · [SVG](figures/speedup-summary.svg)

## 1IEP docking poses

![Overlay of the top-ranked 1IEP docking poses](figures/docking-overlay.png)

AutoDock Vina 1.2.7 and the current FastDock default independently searched the repository's 1IEP receptor, ligand and box. Both runs used Vina scoring, seed 43, four threads, `exhaustiveness=8`, `max_evals=0` and `num_modes=3`. The complete PDBQT files are byte-identical. The three poses score −13.198, −11.217 and −11.065 kcal/mol in rank order. [Parameters, coordinates and file hashes](../benchmarks/docking-figure.json) · [Saved PDBQT](../examples/basic/1iep_docked.pdbqt)

The figure shows the top-ranked pose. Panel A shows the receptor and panel B zooms into the pocket. Gray points and lines show receptor heavy atoms and the Cα backbone trace. Thick blue and thin orange marks show the official Vina and FastDock coordinates, respectively. The poses are overlaid directly in the receptor frame, with 37 ligand heavy atoms visible. The RMSD across all 40 ligand atoms is 0.000 Å at the PDBQT output precision of 0.001 Å. Bonds follow the mapped SDF topology. [Ligand topology and mapping](../examples/basic/1iep_topology.json) · [SVG](figures/docking-overlay.svg)

## Recreate the figures

Run the plotting scripts from the repository root with Python 3.10 or newer.

```bash
python3 -m pip install numpy matplotlib
python3 tools/plot_speedup.py --results-csv benchmarks/target100/results.csv
python3 tools/plot_docking.py
```

Both scripts write PNG and SVG files to `docs/figures/` by default. Use `--output-dir` to choose another location. [Speedup plotting script](../tools/plot_speedup.py) · [Pose plotting script](../tools/plot_docking.py)
