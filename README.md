# FastDock Vina Pro

[English](README.en.md) · [快速开始](#快速开始) · [选姿示例](#延后筛选候选姿势) · [基准测试](#基准测试) · [FastDock 主线](https://github.com/HankerWu/fastdock-vina/tree/main)

FastDock Vina Pro 是基于 [AutoDock Vina](https://github.com/forlilab/AutoDock-Vina) 的 CPU 分子对接工具。给定准备好的受体、配体和搜索盒，程序预测结合姿势，并提供一个用于配体排序的物理分数。

`fastdock-vina-pro` 是 FastDock 的扩展分支。它把搜索、选姿和评分分开，方便定位对接误差。例如，接近晶体结构的姿势排在第二位时，你可以固定坐标检查评分，或改变候选筛选时机，观察哪些姿势能进入最后的精修。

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

[公开基准和命令行回归](docs/BENCHMARKS.md)列出了输入、构建和复算步骤。使用 [Target100](docs/TARGET100.md) 对比耗时，请记录版本、编译选项和线程数，并保持搜索参数一致。主线的计时和 [1IEP 姿势叠合](docs/FIGURES.md)仅对应各自报告中的构建。

比较两个 Pro 版本的延后选姿时，可以用同一工具链编译两个版本，再运行 `python3 benchmarks/check_late_pose_selection.py build/vina /path/to/baseline/vina`。该检查使用仓库内的 1IEP 示例。

## 参与开发

欢迎提交可复现的错误报告和改进。请附上 Git 提交号（`git rev-parse --short HEAD`）、编译器和构建参数、可公开的最小输入、完整命令、预期与实际输出。`vina --version` 显示上游版本号。

## 许可与致谢

本项目采用 [Apache License 2.0](LICENSE)，保留 AutoDock Vina 的版权声明。研究中使用本项目时，请引用 [Trott 与 Olson（2010）](https://doi.org/10.1002/jcc.21334) 和 [Eberhardt 等（2021）](https://doi.org/10.1021/acs.jcim.1c00203)，并注明使用的 FastDock 提交版本。[源码与数据来源](docs/PROVENANCE.md)
