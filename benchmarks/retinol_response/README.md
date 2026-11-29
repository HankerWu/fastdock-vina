# 视黄醇在同一 CHARMM36 蛋白、配体及水参数下的整池比较

3FMZ 接收受体方向有 47 个来自 1RBP 全反式视黄醇的历史盲搜索姿势。使用全部 47 个，保留原研究的 541 姿势、10 个方向、5 个已揭盲家族的分母。这一已知方向的选择依据是可以用原生 CHARMM36 的 RTOL 模板完整描述查询配体。另 494 个姿势本轮未运行此力场。

**结果**　干态静止 CHARMM36 选中 1.557 Å；允许视黄醇与 Met73 一起动后选中 2.777 Å。放入 19 个由空口袋生成的水，允许配体、侧链和水局部响应，产生了 1.051 Å 的近姿，仍把原来的远姿排在首位（13.627 Å）。可用的更好盆地与得到正确首姿，在这个体系上明显分开。固定水占位后作一次有上限的局部松弛，未达到预登记的晋级条件。[原方案](PROTOCOL.md) · [数值恢复追加登记](PRECISION.md)

## 排序与覆盖

下表为全 47 输入的数值恢复敏感性。主分析在两个有水优化臂各有 3 次 CPU 失败，44 个共同可评姿势的首姿和 Oracle 数值与下表相同。静态湿臂的初始能量可在 47/47 个输入上计算。第一组比较的单一方向样本不足以估计跨靶/跨方向分布。

| 干/湿与可动部分 | 原生 CPU 可评 / 申请 | 首姿 Å | Best@3 Å | Best@5 Å | Oracle Å | Regret Å | Oracle 排名 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 干，全部固定 | 47/47 | 1.557 | 1.554 | 1.554 | 1.554 | 0.003 | 2 |
| 干，配体 | 47/47 | 2.783 | 2.715 | 1.502 | 1.502 | 1.281 | 4 |
| 干，配体与 Met73 | 47/47 | 2.777 | 2.708 | 1.471 | 1.471 | 1.305 | 4 |
| 水，全部固定 | 47/47 | 13.569 | 12.940 | 10.287 | 1.554 | 12.015 | 11 |
| 水固定，配体与 Met73 | 44/47 | 13.649 | 13.260 | 13.260 | 1.628 | 12.021 | 29 |
| 水、配体与 Met73 | 44/47 | 13.627 | 13.162 | 13.162 | 1.051 | 12.576 | 28 |

已存的相同静态池，Vina 的首姿 2.854 Å，干 MMFF94s 为 10.382 Å。不同干力场在单个方向上选中了不同结构。此处不能把差异归因给某一单项参数，也不能把静止 CHARMM 胜出推广到其余方向。局优后 CHARMM 的干态两个响应臂都选择了 Vina 静态赢家的后代。[历史同池数据](../physical_reference_round/results/cells.csv) · [CPU 主分析](results/primary/cells.csv) · [恢复后整池逐姿排序及位移](results/recovery/poses.csv)

湿臂在 3FMZ 接收体上没有采用距中心 12 Å 的满占据晶体水，上一轮沉积物筛选在这里返回 0 个位点。这里从未放入配体的受体制备 19 个口袋水，向所有姿势提供完全相同的水数、位置与朝向。湿响应的整池赢家在局优后距离最近水氧仍有 5.835 Å；其水氧最大移动 2.218 Å。1.051 Å 的近姿对应距离为 2.667 和 6.813 Å。近姿的终点总势比错首姿高 1809.50 kJ/mol。这些是含约束的有限步终点，不足以分解该差值来自哪一个水、哪一项能量或平衡占位。恢复后的湿响应臂仍有 46/47 卡在 60 次迭代上限，最大绝对梯度的中位数为 1171 kJ/mol/nm。

## 物理模型与失效核验

- 使用 OpenMM 8.6.1 随附的 charmm36.xml、charmm36/water.xml，完整链 2,742 原子，视黄醇 51 原子。有水模型另含 57 个水原子。RTOL 的 51 原子和所有键在归一化键级图上与完整 RDKit 配体一一对应；另核对 5 个双键与原配体立体 SMILES，模板部分电荷求和为零。所有 47 个配体的重原子与原始 PDBQT 排列及坐标核对，复用了前轮归档的显式氢坐标。受体补 H 时统一采用 pH 7 的单一指派，保留三对二硫键，记录 His 等残基变体。OpenMM 在构造 System 时应用末端和二硫键 patch。单独检查未打 patch 的模板会把链首 GLU 和 6 个半胱氨酸误报为不可参数化，该制备尝试保存在原始归档。[RTOL 参数原文件](https://www.charmm-gui.org/?doc=open_toppar&filename=stream%2Fprot%2Ftoppar_all36_prot_retinol.str) · [OpenMM 对 CHARMM36 版本及配套水的说明](https://docs.openmm.org/latest/userguide/application/02_running_sims.html) · [参数哈希与化学图映射](prepared/preparation.json)
- 运行时读取序列化的完整干/湿 System。保留键角、二面角、CMAP、非键静电、Lennard–Jones 和 1–4 力项，使用 1.2 nm 非周期截断，LJ 从 1.0 nm 开始切换。反应场介电常数 1，无色散尾修正、外部离子和体相。水采用含氢 LJ 的 CHARMM 配套 TIP3P，键角和键长可在势能中响应，未使用刚性水约束。每个可动的非氢原子都以 418.4 kJ/mol/nm² 弹簧系数约束到各自的初始坐标，固定原子照常参与总势。干湿间的绝对总势具有不同组成，只在同一模型内部比较各姿势。没有温度、化学势、游离态配分函数、约束释放或结合自由能。这里的水可移动，数量固定，没有与溶剂库交换。[OpenMM 原生实现](https://github.com/openmm/openmm) · [完整力场与初始坐标](prepared/)
- 三个水–配体重叠最严重而导致 CPU 梯度溢出的起点，其最近全原子距离为 0.127、0.073、0.122 Å。CPU 的势能有限，初始全梯度有无穷值，最终向优化器传入非有限坐标。相同系统的双精度 Reference 后端给出有限初始梯度，最大分量达 2.93×10²⁰ kJ/mol/nm。预先固定使用两个湿臂的同三个 ID 作数值恢复，不改变水、势能、预算或停止规则。所有 6 项得到有限终点。恢复后湿响应臂的 Oracle 从第 26/44 变为第 28/47，首姿、严重错误及主要判断全部保留。初始距离解释了数值病态；对完整蛋白水合热力学的测试仍需要可容纳配体的水放置 / 置换、物理参考和充分松弛、采样。[逐起点 CPU 与双精度 Reference 的力](results/start_audit.csv) · [原始失败](results/primary/failures.csv)
- 两套原始汇总分别从存档坐标独立重算受体坐标系内的对称校正 RMSD。对 182 个原 CPU 有限终点及 6 个恢复终点，在各自原运行后端重新计算全体系总势和约束能，最大差 0.00514 kJ/mol。四臂首个词典序 ID 以双精度逐力分组求和，并对一个视黄醇重原子的 x 坐标作中心差分，和解析梯度之差均低于 5×10⁻⁵ kJ/mol/nm。四臂在全新进程中从头再优化首个 ID，最终可动坐标与主运行逐元素相同。已发布系统和输入档可直接用于重放，不依赖重新放置 H。[全体系独立分项和导数](results/recovery/audit.json) · [重新优化](results/first_native_replay.json)

## 真实工作与复算

四臂主数据分别尝试 47 次，按次序产生 3,165、3,115、3,146、2,940 次全势能及梯度调用（含失败尝试）。合计 12,366 E/G、624.40 进程 CPU 秒，四臂所有分块实测墙钟之和 726.12 秒；并行运行的用户等待时间小于该和。六项双精度恢复另耗 441 E/G、35.07 CPU 秒、35.18 分块墙钟秒；制备另耗 15.87 CPU 秒、16.04 墙钟秒，进程峰值 476,872 KiB，主优化单进程峰值 123,804 KiB。两套终排各约 0.4 CPU 秒，包括原始坐标及参考系恢复。首次整批运行在第十个输入中止，两湿臂中止前共重复完成 18 项、至少 1,193 E/G 和 64.55 墙钟秒；该中止批次的完整 CPU 计时缺失，未计入正常重放的主预算。全部原始分块日志保留每姿势调用数、停止状态、CPU、墙钟和峰值内存。[原始轨迹端点、能量日志与失败](raw.tar.xz)

在仓库根目录执行。快速复算需要 Python、NumPy、SciPy。下列原生复算另用 OpenMM 8.6.1，重新制备时使用 Meeko 0.7.1、RDKit 2025.09.3。坐标 NPZ 的内部单位为 nm，整池统计的 RMSD 为 Å，势能单位为 kJ/mol。归档的 PDB 文件用于可视化（PDB 格式只容纳三字符残基名）；精确初始坐标、四字符 RTOL 模板和力场分别保存在 NPZ、映射与原生 System。

~~~sh
D=benchmarks/retinol_response
export OPENMM_CPU_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONHASHSEED=0
python "$D/verify.py"
python "$D/verify.py" --native
W=$(mktemp -d)
python "$D/prepare.py" "$W/prepared"
for arm in ligand joint fixed responsive; do
  python "$D/run.py" "$D/prepared" "$W/primary" "$arm"
done
python "$D/analyze.py" "$D/prepared" "$W/primary" "$W/ranks"
python "$D/start_audit.py" "$D/prepared" "$W/start.csv"
for arm in fixed responsive; do
  for j in 9 33 40; do
    python "$D/run.py" "$D/prepared" "$W/reference" "$arm" --platform Reference --start "$j" --stop "$((j+1))"
  done
done
python "$D/recovery.py" "$W/primary" "$W/reference" "$W/start.csv" "$W/mixed"
python "$D/analyze.py" "$D/prepared" "$W/mixed" "$W/ranks_recovery"
python "$D/audit.py" "$D/prepared" "$W/mixed" "$W/audit.json"
~~~
