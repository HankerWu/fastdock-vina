# FastDock Vina Pro

[English](README.en.md) · [快速开始](#快速开始) · [选姿示例](#延后筛选候选姿势) · [基准测试](#基准测试) · [FastDock 主线](https://github.com/HankerWu/fastdock-vina/tree/main)

FastDock Vina Pro 是基于 [AutoDock Vina](https://github.com/forlilab/AutoDock-Vina) 的 CPU 分子对接工具。给定准备好的受体、配体和搜索盒，程序预测结合姿势，并提供一个用于配体排序的物理分数。

`fastdock-vina-pro` 分支把搜索、选姿和评分分开。你可以调整哪些候选进入精修，也可以直接给 main 已有的姿势重新打分。在[三套公开基准](#基准测试)的 30 个系列中，有 28 个系列的配体排序经 Pro 复分后更接近实验结果。

## 快速开始

### 编译

需要 Python 3.8 或更高版本、支持 C++14 的 GCC 或 Clang，以及 Boost 开发库。Debian 和 Ubuntu 用户可先运行 `sudo apt-get install git build-essential python3 libboost-all-dev`。

```bash
git clone --branch fastdock-vina-pro --single-branch https://github.com/HankerWu/fastdock-vina.git
cd fastdock-vina
python3 tools/build.py --jobs 4
./build/vina --help_advanced
```

在 macOS 上，安装 Xcode 命令行工具并运行 `brew install boost`。编译时在 `tools/build.py` 的参数中加上 `--boost-prefix "$(brew --prefix boost)"`。[构建脚本](tools/build.py)也支持 `--with-split`（同时编译 `vina_split`）和 `--no-lto`（关闭链接时优化）。

### 第一次对接

[1IEP 示例](examples/basic/)已包含受体、配体和搜索盒。在仓库根目录运行下面的命令，用 4 个 CPU 线程搜索并最多输出 3 个姿势。

```bash
mkdir -p demo_out
./build/vina \
  --receptor examples/basic/1iep_receptor.pdbqt \
  --ligand examples/basic/1iep_ligand.pdbqt \
  --config examples/basic/1iep_receptor.box.txt \
  --cpu 4 --seed 43 \
  --exhaustiveness 8 --num_modes 3 \
  --out demo_out/1iep_out.pdbqt
grep -E 'REMARK (FASTDOCK SCORE|VINA RESULT)' demo_out/1iep_out.pdbqt
```

`demo_out/1iep_out.pdbqt` 中的每个 `MODEL` 对应一个姿势。`REMARK VINA RESULT` 后依次是预测亲和力（kcal/mol）和相对首位姿势的 RMSD 下界与上界（Å）。在同一评分设置下，分数越低越有利。首位姿势的两个 RMSD 都是零，因为它和自身比较。要判断预测是否接近实验结构，需要另行比较晶体坐标。

使用自己的体系时，替换两个 PDBQT 文件，并按[搜索盒示例](examples/basic/1iep_receptor.box.txt)设置 `center_x/y/z` 和 `size_x/y/z`。中心坐标与盒子边长均以 Å 为单位，使用受体的坐标系。

### 用 Pro 分数给配体排序

默认的 `--scoring auto` 保留原生 Vina 的搜索、精修和姿势顺序。它用首位姿势给每个配体计算一个独立的物理排序分，写在首个 `MODEL` 的 `REMARK FASTDOCK SCORE:` 行。终端也会输出 `FASTDOCK SCORE:`。在相同设置下，分数越低越有利。请按这一行给配体排序，`REMARK VINA RESULT` 仍为各姿势的原生 Vina 输出。Pro 分数未经结合自由能标定。

| 配体输入 | 自动选择的评分 |
| --- | --- |
| 普通 PDBQT | `B_core` 使用受体探针、配体几何、原子相互作用和残基接触。 |
| 带 Pro 参数的 PDBQT | `B_donor` 在上述基础上加入扭转偏好和中性羧酸供体修正。 |

**同一配体库应使用同一种评分。** 使用完整模型时，先用 Python 3.10+ 和 RDKit 为带 SMILES 与原子映射的 Meeko 配体准备参数。每个配体只需准备一次，输出文件名须未被占用。对接和评分由 C++ 完成，无需 Python、RDKit 或神经网络。显式指定 `--scoring pro` 可以在缺少参数时报错。

```bash
mkdir -p demo_out
python3 tools/prepare_pro_ligand.py examples/basic/1iep_ligand.pdbqt demo_out/1iep_pro.pdbqt
./build/vina \
  --receptor examples/basic/1iep_receptor.pdbqt \
  --ligand demo_out/1iep_pro.pdbqt \
  --config examples/basic/1iep_receptor.box.txt \
  --scoring pro --cpu 4 --seed 43 --exhaustiveness 8 --num_modes 3 \
  --out demo_out/1iep_pro_out.pdbqt
grep 'REMARK FASTDOCK SCORE' demo_out/1iep_pro_out.pdbqt
```

Pro 适用于明确指定搜索盒、直接提供刚性受体、每次对接一个配体的原生 Vina 设置，支持 `--batch`、`--local_only` 和 `--score_only`。复分时用原制备配体搭配 `--pose_coordinates`，保留相同的参考构象和盒中心。显式指定 `--scoring vina` 可获得原版输出。柔性受体、读入地图、自动定盒及下方的延后选姿等模式沿用各自原有评分。

### 延后筛选候选姿势

默认的 `--pose_selection native` 根据网格能量合并多条搜索轨迹的候选。对单配体、显式刚性受体的 Vina 对接，`late` 先用受体原子重新计算相互作用能，加上配体内能，再按能量和姿势间距离筛选精修候选。

下面沿用相同的随机种子、轨迹数和输出上限，将结果写入另一个文件。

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

留意终端中的 `Late pose selection`。`saved` 是各轨迹保留的候选总数，`refine` 是送入精修的数量，`refinement_calls` 还计入重试，`retained` 是精修筛选后保留的数量。若希望让更多候选进入精修，可加 `--refine_candidates 9`。这会提高计算预算上限，输出仍至多 3 个姿势。

## 常用操作

| 任务 | 用法 |
| --- | --- |
| 复算已有姿势 | 用 `--score_only` 固定坐标。比较同一配体的多个姿势时，用 [`--pose_coordinates`](docs/FIXED_POSE_TOPOLOGY.md) 保留原配体拓扑。 |
| 保留搜索中的候选姿势 | 对单配体刚性受体使用 [`--pose_selection late --trajectory_archive accepted`](docs/TRAJECTORY_ARCHIVE.md)。 |
| 局部精修 | 用 `--local_only` 从输入坐标开始优化，跳过全局搜索。 |
| 批量对接 | 用 `--batch FILE... --dir DIR` 替换 `--ligand` 和 `--out`，先创建输出目录。`--ligand FILE...` 会让多个配体同时对接。 |
| 切换评分函数 | Vina 和 Vinardo 可直接读取受体。使用 [AutoDock4](docs/AD4.md) 时，用 `--scoring ad4 --maps PREFIX` 读取预计算的地图。 |

<details>
<summary>柔性受体与精修选项</summary>

### 柔性受体的固定锚原子

用 `--receptor` 和 `--flex` 分别提供同一受体中互不重叠的刚性和柔性部分。柔性文件内的固定轴锚原子通常是 Cα 和 Cβ。它们的位置固定，仍参与 Vina 和 Vinardo 的显式配体相互作用计算。

### 显式精修的 Armijo 回退线搜索

刚性受体、单配体的 Vina 对接可用 `--refinement_optimizer armijo` 改变末端精修的步长选择。`--refinement_optimizer geometry` 还会根据重原子位移调整旋转和扭转步长。

</details>

## 基准测试

### Pro 和 main 的配体排序对比

我们在 [DrugLens 论文表 1](https://arxiv.org/html/2612.14272v1#S5) 中的三套公开基准上比较了两个分支。**固定 main 的首位姿势，改用 Pro 的 `B_core` 评分，平均 Spearman ρ 从 0.077 提高到 0.300**。其中 28 个系列的排序改善，2 个下降。

首姿指每次对接排在第一位的姿势。表头括号内是配体记录数。我们在每个系列内计算排序分与实验结合自由能的 Spearman ρ，先平均两个种子的 ρ，再对各系列等权平均。ρ 越高，排序越接近实验结果。

| 首姿来源 | 排序分 | JACS (199) | Merck (262) | Hermite (107) | 30 系列 (568) |
| --- | --- | ---: | ---: | ---: | ---: |
| main | Vina | −0.025 | −0.041 | 0.202 | 0.077 |
| main | Pro `B_core` | 0.203 | 0.206 | 0.409 | **0.300** |
| main | Pro `B_donor` | 0.184 | 0.201 | 0.406 | 0.292 |
| Pro | Vina | −0.058 | 0.041 | 0.025 | 0.007 |
| Pro | Pro `B_core` | 0.162 | 0.245 | 0.218 | 0.210 |
| Pro | Pro `B_donor` | 0.157 | 0.243 | 0.235 | 0.216 |

**搜索的影响因数据集而异。** 固定 `B_core` 时，Pro 搜索在 Merck 上的排序更好，main 在 JACS 和 Hermite 上更好。两边都采用低预算搜索和默认选姿。该测试衡量配体排序，无法判断哪个分支更接近晶体姿势，也没有比较 `--pose_selection late`。

<details>
<summary>数据来源、运行参数和不确定性</summary>

- **数据**来自 [Uni-FEP](https://github.com/dptech-corp/Uni-FEP-Benchmarks/tree/433cfa9e7c49cbc58b668270aad63068c5d950c6)，Merck 中的 SYK 和 TNKS2 按[早期公开清单](https://github.com/MCompChem/fep-benchmark/tree/baecc5f46730e95e36bd5ff0930f8a3cc717ba35)分别保留 44 和 27 条。三个基准有 8、8、14 个系列，逐靶数量与 [DrugLens 附录 G](https://arxiv.org/html/2612.14272v1#A7) 一致。无法确认分子清单逐条相同。这些数据在开发中用过，表中为 FastDock 本地实测。
- **搜索**使用 [main 19707a0](https://github.com/HankerWu/fastdock-vina/commit/19707a03b79ff93741660b7a28be786354ca8981) 和 [Pro 56cc33d](https://github.com/HankerWu/fastdock-vina/commit/56cc33d765dfabf754829b745f7b1294d9a7a94b)，均为 Linux x86-64、GCC 13.3、Boost 1.83、C++14 静态构建，关闭 LTO（main 用 Ubuntu GCC，Pro 用 conda-forge GCC）。两者使用相同的受体与配体。搜索盒为边长 30 Å 的立方体，中心位于参考配体的重原子质心。每条记录用种子 `73191` 和 `86417` 各运行一次，参数为 `--cpu 1 --exhaustiveness 1 --max_evals 1000 --num_modes 9`。
- **评分**以每次对接的首个 `MODEL` 为准。Vina 分数取自 `REMARK VINA RESULT`。用 Pro 复分 main 的结果时，将首个完整模型保存为 `first.pdbqt`，用原制备配体和 `--score_only --pose_coordinates first.pdbqt`，固定盒中心，将边长放宽至 60 Å 以容纳越界姿势。普通配体和带参数配体分别得到 `B_core` 和 `B_donor`。每个分支的 1,136 次对接均纳入统计，包括极端值。
- **95% 区间**来自按系列配对的 10,000 次自助重抽样（种子 `43`）。相对 main 原生分，固定 main 首姿改用 `B_core` 的 ρ 增量为 +0.223（+0.151 至 +0.295）。同时改用 Pro 搜索和 `B_core` 的增量为 +0.133（−0.032 至 +0.290），仍有下降的可能。
- **两个种子的合并方式会影响结果。** 若改为先平均同一配体的两个分数再排名，main 原生、main 首姿配 `B_core`、Pro 首姿配 `B_core` 的平均 ρ 分别为 0.127、0.314、0.130。

</details>

### 运行时间与回归检查

[公开基准和命令行回归](docs/BENCHMARKS.md)列出了输入、构建和复算步骤。使用 [Target100](docs/TARGET100.md) 对比耗时，请记录版本、编译选项和线程数，并保持搜索参数一致。主线的计时和 [1IEP 姿势叠合](docs/FIGURES.md)仅对应各自报告中的构建。

比较两个 Pro 版本的延后选姿时，可以用同一工具链编译两个版本，再运行 `python3 benchmarks/check_late_pose_selection.py build/vina /path/to/baseline/vina`。该检查使用仓库内的 1IEP 示例。

## 参与开发

欢迎提交可复现的错误报告和改进。请附上 Git 提交号（`git rev-parse --short HEAD`）、编译器和构建参数、可公开的最小输入、完整命令、预期与实际输出。`vina --version` 显示上游版本号。

## 许可与致谢

本项目采用 [Apache License 2.0](LICENSE)，保留 AutoDock Vina 的版权声明。研究中使用本项目时，请引用 [Trott 与 Olson（2010）](https://doi.org/10.1002/jcc.21334) 和 [Eberhardt 等（2021）](https://doi.org/10.1021/acs.jcim.1c00203)，并注明使用的 FastDock 提交版本。[源码与数据来源](docs/PROVENANCE.md)
