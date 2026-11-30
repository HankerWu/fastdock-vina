# 人源 MGAM 的同源与双向交叉对接

在 [9623796](https://github.com/HankerWu/fastdock-vina/commit/96237968c4f0a5a16ac9716458274b90cf3ca8aa) 冻结源码、实验方向、分母及失败预测，随后运行所有五配置。3L4U 的 de-O-sulfonated kotalanol 使用 CCD 指定的 +1 微态，3L4W 的 miglitol 使用 CCD 中性微态。两晶体属于相同靶点。交叉方向用各 50 个口袋 Cα 对齐，残差均为 0.192 Å。相对 139 个既有靶点档案，最大序列相同比例 0.177；可计算的 120 个档案中两受体的最大口袋相似度为 0.444、0.430，未发现已记录的共有 Pfam 或骨架。19 个早期靶点缺乏可比口袋。全部逐靶点比对、阈值和缺失值在归档的 freeze.json 中。数据来源为 [3L4U](https://www.rcsb.org/structure/3L4U)、[3L4W](https://www.rcsb.org/structure/3L4W) 及 [UniProt O43451](https://www.uniprot.org/uniprotkb/O43451/entry)。

| 每配置 8 项 | Top-1 | Best@5 | Oracle | Regret | 跨受体 Top-1 | >5 Å 首姿 |
|---|---:|---:|---:|---:|---:|---:|
| 官方 Vina | 7.960 | 6.126 | 5.946 | 2.014 | 7.461 | 7 |
| 原始 FastDock | 7.960 | 6.126 | 5.946 | 2.014 | 7.461 | 7 |
| 稳定 Pro | 7.490 | 6.851 | 6.298 | 1.192 | 7.230 | 7 |
| Halton | 9.884 | 9.477 | 9.335 | 0.548 | 9.675 | 8 |
| IID | 7.480 | 7.480 | 7.480 | 0.000 | 8.510 | 7 |

名义穷尽度 3、每轨迹上限 12000；每个方向均使用种子 410017 与 410029。40/40 个池非空，全部模式均超过 2 Å。Halton 首姿较生产和两份上游分别恶化 2.394 和 1.923 Å；池内最低误差也较生产增加 3.038 Å。相同分子和受体的重复种子可用于考查搜索变化；这些重复给出的分母仍只有一个新靶点。固定受体、去水及单一配体微态限制解释范围。

离线复算使用原始存档、收据及依赖库。从仓库根目录运行：

```bash
d=benchmarks/research_rebuild/mgam
python "$d/seal.py" unpack /tmp/fastdock-mgam
python "$d/evaluate.py" /tmp/fastdock-mgam /tmp/fastdock-mgam-tables
diff -r "$d/results" /tmp/fastdock-mgam-tables
```

重新执行搜索时，使用同级 native/README.md 的三控制 ELF 索引及重建后的候选二进制，在新目录解包后调用 evaluate.py 的 `--bins /path/to/binaries.json --candidate /path/to/vina`。重测时钟取决于宿主。制备依赖、原始 PDB/CCD、UniProt 响应、交叉对齐、精确原子映射、原生坐标以及逐作业时间和命令均附在原始归档或同目录脚本；逐模式和分位数见 [results/](results/)。
