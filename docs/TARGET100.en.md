# FastDock CPU docking benchmark on 100 targets

[简体中文](TARGET100.md)

The default FastDock build was **2.336×** faster in wall time than official AutoDock Vina 1.2.7 across 100 human proteins (95% interval 2.273–2.404). FastDock was faster on all 100 targets, and all 100 paired output PDBQT files were byte-identical. Individual wall-time speedups ranged from 1.816× to 3.364×. [Per-target measurements](../benchmarks/target100/results.csv)

![Paired wall times and speedups across 100 targets](figures/speedup-summary.png)

| Metric | Official AutoDock Vina 1.2.7 | FastDock |
| --- | ---: | ---: |
| Successful targets | 100/100 | 100/100 |
| Sum of wall times for 100 processes | 1,315.32 s | 542.70 s |
| Sum of CPU times for 100 processes | 4,542.63 s | 2,076.28 s |
| Median peak RSS per process | 487.37 MiB | 24.24 MiB |
| Mean best score across targets | −9.755 kcal/mol | −9.755 kcal/mol |

The geometric mean CPU speedup was 2.050×. The output contained three modes for 89 targets, two for seven targets, and one for four targets. The CSV preserves the score of every mode in kcal/mol and the SHA-256 of every complete pose file. PDBQT equality is measured at the CLI output precision.

For each target, the wall-time speedup is the official wall time divided by the paired FastDock wall time. The overall speedup is the geometric mean of those 100 ratios. The 95% interval uses 10,000 bootstrap resamples with replacement at the target level and fixed random seed 240317. Each resample takes the mean of 100 paired log ratios. The reported bounds are the exponentiated 2.5th and 97.5th percentiles. The wall times in the table are sums across processes, which ran concurrently. [Statistics script](../tools/summarize_target_benchmark.py)

## Builds and measurement conditions

| Engine | Source commit | SHA-256 of measured binary |
| --- | --- | --- |
| Official AutoDock Vina 1.2.7 | `8eb40404f4f45608acb3b01427587ac049f27c1f` | `eef47f027fc9cbd55178f01fab61c7cfddc2f0ed7792919253a972da0a3aa94b` |
| FastDock with link-time optimization (LTO) | `e9ba9495788d5ce85d97c0126e0927c81f494646` | `f083b372c299952041b8d806eb7cb2a63b602c30445424a5815a18f4a987c406` |

Measurements used a shared Intel Xeon Platinum 8362 host (x86-64) with Ubuntu 22.04.5 LTS, Linux 5.4.250, GCC 11.4.0 and static Boost 1.67. Both builds used `-O3 -DNDEBUG -std=c++14 -pthread -fvisibility=hidden`. FastDock also used `-flto=4`. Each process was pinned to four physical cores, with five groups processing targets concurrently. The paired engines used the same group for a given target. Of these two engines, official Vina ran earlier on 50 targets and FastDock ran earlier on 50. Wall time covers process start, input loading, grid construction, search and pose output. Input staging and result archival were outside the timed interval. CPU time is child-process user plus system time.

Both engines used Vina scoring, seed 43, eight search trajectories (`--exhaustiveness 8`), the default full evaluation budget (`--max_evals 0`), at most three output modes, and the default 0.375 Å grid spacing and 3 kcal/mol energy range. This benchmark measures end-to-end performance of the Vina scoring path. [Official release tag](https://github.com/forlilab/AutoDock-Vina/releases/tag/v1.2.7) · [AD4 comparison](AD4.en.md)

## Frozen inputs and licensing

Each target has one receptor, one co-crystal ligand and one box. The benchmark used one structure per UniProt accession and verified the human target and author chain with PDBe SIFTS. Selection retained the ten previous public co-crystals first, then considered DUD-E target names and other public PDB candidates in accession order. The first 100 of 105 proteins that passed the short CLI search were frozen. Selection criteria covered provenance, identity, coordinates and executability. [Input manifest and SHA-256 hashes](../benchmarks/target100/panel.json) · [Target sources, author chains and ligand CCD IDs](../benchmarks/target100/targets.csv) · [PDBe SIFTS](https://www.ebi.ac.uk/pdbe/docs/sifts/)

- For 73 cases, the preparation starts from the official DUD-E receptor and crystal-ligand files. Open Babel 3.1.0 converts them to PDBQT. Each box is centered on the crystal ligand's heavy-atom bounding box, with 6 Å on each side and a minimum edge length of 20 Å. The public preparation script downloads these inputs from DUD-E. One receptor PDBQT remark contains a preparation filename and can differ with the path. The script uses a fixed basename in that remark and verifies the complete receptor against its portable SHA-256 and checks the ligand and box against their original SHA-256 hashes. DUD-E offers public downloads. The consulted pages do not identify an explicit redistribution license for its prepared files. [DUD-E downloads](https://dude.docking.org/targets/) · [DUD-E publication](https://doi.org/10.1021/jm300687e)
- The other 27 cases are local preparations of public RCSB PDB co-crystals. The public script restores their prepared receptors, ligands and individual boxes from the archive in this repository and checks each file against its original SHA-256. The wwPDB dedicates its archive data to the public domain under CC0 1.0. Source links in the target table identify the original entries. [Prepared-input archive](../benchmarks/target100/rcsb-inputs.tar.gz) · [wwPDB usage policy](https://www.wwpdb.org/about/usage-policies)

## Recompute the results or rerun the benchmark

Recompute the published statistics and redraw the figure from the repository root. Plotting requires Matplotlib.

```bash
python3 tools/summarize_target_benchmark.py
python3 tools/plot_speedup.py
```

A full rerun requires Linux, Python 3.9+ and Open Babel 3.1.0. The preparation script uses `obabel` from PATH or a path supplied with `--obabel`. For an offline DUD-E cache, use `--dude-dir DIR` with the original files under `DIR/<target>/`. Prepare the inputs and point `FASTDOCK_BENCH_BOOST_PREFIX` to a Boost 1.67 installation with headers and static libraries. The FastDock build enables the measured LTO option automatically for GCC on Linux x86-64.

```bash
python3 tools/prepare_target_inputs.py --output-dir build/target100-inputs

git clone --depth 1 --branch v1.2.7 https://github.com/forlilab/AutoDock-Vina.git build/target100-official-source
mkdir -p build/target100-official-source/tools
cp benchmarks/target100/engines/build-official.py build/target100-official-source/tools/
python3 build/target100-official-source/tools/build-official.py \
  --jobs 4 --boost-prefix "$FASTDOCK_BENCH_BOOST_PREFIX" --output-dir build/target100-official --binary-only
python3 tools/build.py \
  --jobs 4 --boost-prefix "$FASTDOCK_BENCH_BOOST_PREFIX" --output-dir build/target100-fastdock --binary-only
```

The example uses the five recorded CPU groups. On a different topology, use locally available groups of four distinct physical cores. This replay launches just the two published engines. The measured confirmation wave included additional candidates, so replay order and concurrent load may differ.

```bash
python3 - <<'PY'
import json
from pathlib import Path

out = Path("build/target100-replay")
out.mkdir(parents=True, exist_ok=True)
engines = [
    {"id": "official-v1-2-7", "binary": "../target100-official/vina"},
    {"id": "current-lto", "binary": "../target100-fastdock/vina"},
]
config = {
    "panel": "../target100-inputs/panel.json",
    "engines": "engines.json",
    "output": "results",
    "cores": [[0, 1, 2, 3], [4, 5, 6, 7], [16, 17, 18, 19],
              [32, 33, 34, 35], [48, 49, 50, 51]],
    "order_seed": 43043,
    "search": {"exhaustiveness": 8, "max_evals": 0, "num_modes": 3, "seed": 43},
}
(out / "engines.json").write_text(json.dumps(engines))
(out / "config.json").write_text(json.dumps(config))
PY

python3 tools/benchmark_targets.py build/target100-replay/config.json
python3 tools/summarize_target_benchmark.py --from-run build/target100-replay/results \
  --results-csv build/target100-replay/results.csv
```

On resume the runner verifies frozen inputs and binaries, reuses completed target groups, and reruns interrupted targets with their reference. Use `--retry-failures` to rerun failed groups.
