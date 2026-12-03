# Source and data credits

[简体中文](PROVENANCE.md)

## Version identification

FastDock derives from AutoDock Vina commit `3c65c0b3e6c2c1d183f6a175ecb65e3c5ba91645`, 27 commits after the official v1.2.7 tag. The CLI reports the upstream identifier `v1.2.7-27-g3c65c0b` for `--version`. To identify a FastDock build, record its repository commit, compiler and flags, and executable SHA-256. [Upstream source](https://github.com/forlilab/AutoDock-Vina/tree/3c65c0b3e6c2c1d183f6a175ecb65e3c5ba91645) · [Build script](../tools/build.py)

Both release benchmarks used the official v1.2.7 tag as the reference and FastDock's default Linux x86-64 GCC build with LTO. The tested FastDock engine and this release share the same Git tree for `src/`, `ee5bab50c4baa84d30e1031486645dbc8924d6d0`. Check it with `git rev-parse HEAD:src`. The reports give the build flags, measured binary hashes and paired outputs. [100-target report](TARGET100.en.md) · [AD4 report](AD4.en.md)

## Data sources

- The bundled 1IEP ligand, receptor and search box come from the pinned upstream example. The ligand SDF supplies connectivity and bond orders, and the topology file records atom correspondence. The overlay uses coordinates from independent runs of the two engines. [Original example](https://github.com/forlilab/AutoDock-Vina/tree/3c65c0b3e6c2c1d183f6a175ecb65e3c5ba91645/example/basic_docking/solution) · [Topology](../examples/basic/1iep_topology.json) · [Figure data](FIGURES.en.md)
- The 100-target panel includes 73 DUD-E complexes and 27 public RCSB PDB complexes. Each row identifies the UniProt accession, PDB entry, chain, ligand and source. The bundled prepared-input archive contains the 27 RCSB cases. Cite the original structures and datasets used in your work. [Source table](../benchmarks/target100/targets.csv) · [Preparation and terms](TARGET100.en.md) · [DUD-E publication](https://doi.org/10.1021/jm300687e)
- The AD4 maps, flexible residues and ligands come from official Vina examples. The AD4 report lists the upstream commit, filenames, map channels and commands. [AD4 inputs](AD4.en.md)

FastDock is distributed under Apache License 2.0 and retains upstream attribution. Please cite the original Vina paper and the Vina 1.2.0 paper when using the software in research. [License](../LICENSE) · [Trott & Olson, 2010](https://doi.org/10.1002/jcc.21334) · [Eberhardt et al., 2021](https://doi.org/10.1021/acs.jcim.1c00203)
