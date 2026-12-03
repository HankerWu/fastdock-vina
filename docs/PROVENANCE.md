# 源码与数据来源

[English](PROVENANCE.en.md)

## 版本标识

FastDock 派生自 AutoDock Vina 的提交 `3c65c0b3e6c2c1d183f6a175ecb65e3c5ba91645`，位于官方 v1.2.7 标签之后 27 个提交。CLI 的 `--version` 显示上游标识 `v1.2.7-27-g3c65c0b`。记录 FastDock 构建时，可同时记录仓库提交、编译器与选项，以及可执行文件的 SHA-256。[上游源码](https://github.com/forlilab/AutoDock-Vina/tree/3c65c0b3e6c2c1d183f6a175ecb65e3c5ba91645) · [构建脚本](../tools/build.py)

两个发布基准的官方对照都来自 v1.2.7 标签，FastDock 使用本仓库的引擎源码及 GNU/Linux x86-64 的默认 GCC LTO 参数。受测 FastDock 和本发布版的 `src/` Git 树均为 `ee5bab50c4baa84d30e1031486645dbc8924d6d0`，可用 `git rev-parse HEAD:src` 核验。完整的编译条件、受测二进制哈希和逐项输出见[百靶报告](TARGET100.md)和[AD4 报告](AD4.md)。

## 数据与署名

- 仓内 1IEP 的配体、受体和搜索盒取自固定上游快照。配体键及键级来自同例的 SDF，原子对应关系存于拓扑文件中，叠加图使用两版针对同一输入独立生成的坐标。[上游示例](https://github.com/forlilab/AutoDock-Vina/tree/3c65c0b3e6c2c1d183f6a175ecb65e3c5ba91645/example/basic_docking/solution) · [拓扑](../examples/basic/1iep_topology.json) · [绘图数据](FIGURES.md)
- 百靶用例由 73 个 DUD-E 复合物与 27 个公开 RCSB PDB 复合物组成。每一行记录 UniProt、PDB、链、配体及来源。仓内的制备输入归档只含后 27 例。请引用所用的原始结构和数据集。[来源清单](../benchmarks/target100/targets.csv) · [制备与使用条件](TARGET100.md) · [DUD-E 论文](https://doi.org/10.1021/jm300687e)
- AD4 地图、柔性残基和配体来自官方示例。报告列出固定提交、文件前缀、图层和复跑参数。[AD4 输入](AD4.md)

FastDock 按 Apache License 2.0 发布并保留上游署名。使用本项目进行研究，请引用 Trott 与 Olson 的 Vina 原始论文和 Eberhardt 等人的 Vina 1.2.0 论文。[许可证](../LICENSE) · [Trott & Olson, 2010](https://doi.org/10.1002/jcc.21334) · [Eberhardt et al., 2021](https://doi.org/10.1021/acs.jcim.1c00203)
