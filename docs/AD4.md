# FastDock AD4 发布版验证

[English](AD4.en.md) · [Vina 百靶对照](TARGET100.md)

直接比较官方 AutoDock Vina v1.2.7 与 FastDock 的发布用链接时优化构建。六套官方地图示例各运行两个种子，共 24 次完整搜索，全部成功。12 组成对的完整 PDBQT 全部逐字节一致，最佳分数差均为 0.000 kcal/mol。 [逐对计时、峰值内存、分数与文件 SHA-256](../benchmarks/target100/ad4.csv)

| 种子 | 逐字节一致 | 墙钟加速比 | CPU 加速比 | 官方 → FastDock 墙钟合计（秒） | 官方 → FastDock CPU 合计（秒） |
| --- | ---: | ---: | ---: | ---: | ---: |
| 42 | 6/6 | 2.958× | 2.956× | 207.309 → 73.598 | 207.028 → 73.594 |
| 43 | 6/6 | 2.778× | 2.774× | 190.052 → 70.864 | 189.598 → 70.795 |
| 两轮 | 12/12 | 2.867× | 2.863× | 397.361 → 144.463 | 396.626 → 144.388 |

每对加速比为官方耗时除以 FastDock 耗时。表中对各对取等权几何平均。FastDock 在 12 对搜索的墙钟和 CPU 时间上均更短。官方与 FastDock 的峰值 RSS 范围分别为 89,368–850,196 KiB 和 23,480–76,944 KiB。本页结果限于这些输入和单线程完整搜索。

## 输入

地图和配体取自官方 AutoDock Vina `bb64e5e26b520569a86360d69248069b5e665b3f` 的 `example/` 目录。表中的配体和柔性文件都与相应地图前缀在同一个目录。按 `前缀.图层.map` 读取地图，其中 `e` 为电势，`d` 为去溶剂化。地图已经包含对应刚性受体的信息。 [官方示例文件](https://github.com/forlilab/AutoDock-Vina/tree/bb64e5e26b520569a86360d69248069b5e665b3f/example)

| 用例 | `example/` 下的地图前缀 | 配体 PDBQT | 柔性残基 PDBQT |
| --- | --- | --- | --- |
| 1IEP | `basic_docking/solution/1iep_receptor` | `1iep_ligand.pdbqt` |  |
| 1FPU 柔性受体 | `flexible_docking/solution/1fpu_receptor_rigid` | `1iep_ligand.pdbqt` | `1fpu_receptor_flex.pdbqt` |
| 1S63 含锌受体 | `docking_with_zinc_metalloproteins/solution/protein_tz` | `1s63_ligand.pdbqt` |  |
| 1UW6 有水位点 | `hydrated_docking/solution/1uw6_receptor` | `1uw6_ligand.pdbqt` |  |
| 5X72 双配体 | `mulitple_ligands_docking/solution/5x72_receptor` | 依次为 `5x72_ligand_p59.pdbqt`、`5x72_ligand_p69.pdbqt` |  |
| BACE1 大环配体 | `docking_with_macrocycles/solution/BACE_1_receptor` | `BACE_1_ligand.pdbqt` |  |

1IEP、1FPU、5X72 的地图图层为 `A B Br C Cl F HD I N NA OA P S SA Si d e`。1UW6 增加 `W`。1S63 使用 `A C Cl HD N NA OA d e`。BACE1 使用 `A C HD N OA d e`。

## 构建与复跑

对照版为 AutoDock Vina 正式标签 `v1.2.7`，源码提交 `8eb40404f4f45608acb3b01427587ac049f27c1f`，可执行文件 SHA-256 为 `eef47f027fc9cbd55178f01fab61c7cfddc2f0ed7792919253a972da0a3aa94b`。FastDock 使用现行发布的 GCC 链接时优化构建，受测 ELF SHA-256 为 `f083b372c299952041b8d806eb7cb2a63b602c30445424a5815a18f4a987c406`。两版均用 GCC 11.4.0 和 Boost 1.67 构建。 [官方发布](https://github.com/forlilab/AutoDock-Vina/releases/tag/v1.2.7) · [引擎构建说明](TARGET100.md)

每个用例使用种子 42 和 43。每次运行一个线程、一条轨迹，`--max_evals 0` 沿用完整搜索预算，最多写出三个模式。保留默认评分权重、最小 RMSD 和能量窗口。Linux 测试机为 Intel Xeon Platinum 8362，每组输入在同一核心比较，第二个种子倒转版本次序。CSV 记录每对的核心和首跑版本。计时包括 CLI 启动、地图加载、搜索和写出。复制输入在计时窗外。CPU 时间为用户态和内核态之和，峰值 RSS 单位为 KiB，分数单位为 kcal/mol。 [逐对原始值](../benchmarks/target100/ad4.csv)

下面是 Bash 下的一次 1IEP 复跑。令 `VINA_BIN` 指向要运行的版本，`VINA_EXAMPLES` 指向上述提交的 `example/`，并为每版、每例、每个种子使用独立的输出名。1FPU 另传 `--flex`，5X72 在同一个 `--ligand` 之后按表中顺序传入两个文件。

```bash
case_dir="$VINA_EXAMPLES/basic_docking/solution"
taskset -c 44 "$VINA_BIN" \
  --scoring ad4 --maps "$case_dir/1iep_receptor" \
  --ligand "$case_dir/1iep_ligand.pdbqt" \
  --cpu 1 --exhaustiveness 1 --max_evals 0 --num_modes 3 \
  --seed 42 --verbosity 0 --out 1iep_seed42_out.pdbqt
```
