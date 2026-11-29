# 同一起点局优、种群全局搜索和全原子评分的交叉验证

八成员差分进化在五靶八种子的固定交叉对接格把首姿均值从原始 FastDock 的 4.130 Å 降至 2.978 Å，均匀重抽为 3.614 Å。20 个旧交叉格、五个原生默认格、独立 KEAP1 交叉和新 KEAP1 的 SPR 亲和力方向均落后父版。**保留生产版 1c672a8。** 后续优先检验种群失去多样性后的计算分配，并以独立物理模型检验全池终排。[四个真实源码及 ELF](comparison/builds.json) · [候选源码](https://github.com/HankerWu/fastdock-vina/commit/45b31ce700ff4700774eb2b065dda780a228b59b) · [独立随机重抽源码](https://github.com/HankerWu/fastdock-vina/commit/c18b1d44e43d080193d2c5e9e5a0481246a2a0dd)

## 相同起点经两个求解器会去往何处

五靶、双向、旧两种子、每格三条真实轨迹。每个来源在每条轨迹的首尾之间等提议序号取 12 个输入，保留未接受、重复和远姿。在双精度根平移、单位四元数和周期扭转中分别重放父版与生产局优。三源共 2,160 次提议出现，按受体与查询区分有 2,057 个不同的全精度构象。20 个生产观察器裸输出和三段 E/G 均复现历史生产池。父版和候选前驱的同源局优返回与封存的 H 坐标、能量、调用数逐一相符。在第三个来源将真实生产执行和它自己的重放直接比较，720 个 H 再次相同。[初始交叉方案](PROTOCOL.md) · [生产来源与初始导数的追加登记](MAP_EXTENSION.md) · [反事实的原始命令与事件](maps/) · [生产来源、两套梯度、坐标与原始输出](energy/)

| 提议来自 | 进入局优前的 RMSD | 父版局优后 | 生产局优后 | 父版 / 生产每格最近输出 | 父版 / 生产平均 E/G |
|---|---:|---:|---:|---:|---:|
| 父版 05ec6ed | 6.793 | 6.630 | 6.710 | 2.383 / 2.387 | 44.46 / 36.84 |
| 生产 1c672a8 | 9.614 | 9.236 | 9.472 | 3.179 / 3.462 | 53.59 / 41.18 |
| 已拒的局优前状态链 b31e1ca | 11.467 | 10.046 | 10.289 | 3.241 / 3.403 | 72.10 / 64.78 |

表内误差为 Å。先对格内选定提议求均值或最小值，再在 20 格等权汇总。父版与生产这两类来源互换后，同一求解器的终点均值相差 2.606 或 2.762 Å；对相同父版或生产输入只换求解器，相差 0.080 或 0.236 Å。在父版来源上，两套求解器都从远姿跨入 2 Å 内 10 次，从近姿逃出 2 次。在生产来源上，两者都捕获 7 次，分别逃出 1、0 次。父版来源起点本来已有 43 个近姿，生产有 23 个。输入分布是这一条件实验中较大的差异来源；它本身又是先前许多步局优、接受、保存和继续变异形成的结果。[逐方向、每格、两类局优](energy/cells.csv) · [捕获、逃离及均值](energy/summary.csv)

两个真实实现对 2,160 个相同起点给出的 hunt 能量和梯度的每一分量都一致。按保留到 0.001 Å 的重原子坐标，其中 1,660 次在盒内、500 次有重原子越界，22 次最靠近界面的距离不超过 0.0005 Å。起点目标一致没有测试沿每一条下降路径的场是否一致。父版来源上的中位能量变化，父版局优为 −2.644，生产为 −4.308。生产来源上为 −1.921 和 −5.229。更大的经验能量降幅伴随略差的平均几何结果。坐标在受体框架内直接比较；交叉参照由配体原沉积结构随局部口袋 Cα 变换得到。轨迹按提议序号抽样，不能作为平衡采样或固定物理时间抽样。原生 A/S 字段来自实际历史，重排、截短的重放有自己的竞争者和随机序列，两套 A/S 在明细中单列。[全梯度及独立坐标复算](energy/verification.json)

## 跨家族结构与同测定亲和力

| 外检格，每份源码 | 可评 | 官方 / 父版 Top-1 | 生产 | 差分种群 | 官方 / 父版 Oracle | 生产 | 差分种群 |
|---|---:|---:|---:|---:|---:|---:|---:|
| KEAP1 同晶 | 8 / 12 | 4.711 | 4.304 | 5.436 | 4.116 | 3.919 | 4.279 |
| KEAP1 双向交叉 | 8 / 24 | 4.451 | 4.562 | 5.798 | 2.963 | 3.586 | 4.787 |
| USP7 同晶 | 4 / 12 | 9.278 | 9.263 | 8.280 | 6.782 | 8.544 | 5.795 |
| USP7 双向交叉 | 0 / 24 | — | — | — | — | — | — |

第一次登记为四份沉积及每源 32 格，同晶 8/16、交叉 0/16 可评。记录制备排除后、运行外检预测前，另登记每靶一份沉积；额外 40 格中同晶 4/8、交叉 8/32 可评。两批共完成 20/72 格/源。4L7B 距省略非水原子 3.973 Å，5NGE 距修复重原子 5.592 Å，5VS6 距省略非水原子 3.911 Å。两个合格 KEAP1 受体的匹配口袋有 64 个 Cα，配准 RMSD 为 0.285 Å。可评的三张配体图与冻结的 66 个历史 Murcko 骨架无完全相同项。四枚种子共享同一对复合物。USP7 四个候选首姿均大于 5 Å，均值改善没有使该实例获得可靠首姿。全部 80 次外部裸执行共有 720 个模式，完整逐模分布、配对变化及排除记录如下。[原登记与追加分母](comparison/external.csv) · [KEAP1](KEAP1/) · [USP7](USP7/) · [骨架](comparison/scaffolds.csv) · [40 个上游插桩与裸池的逐字节核对](counts/)

同测定固定 187 对，官方 / 父版 / 生产 / 候选为 93 / 93 / 90 / 103，额外已披露的 BACE1 六个类似物分别是 17 / 17 / 12 / 15，分母 26。新增直接 SPR 使用来自同一实验的重组人 KEAP1。数据库 29 条原记录中有 21 条 Kd、11 个正值精确 Kd，最初七个图完成盲搜。作者材料确认 9 号实测为非对映体混合物，5 号的结构图和数据库均为二酸。按实体一致性主分析保留六个，12 个相差至少三倍的配对，四源为 5 / 5 / 4 / 3。该身份复核发生在七图分数产生后，同时保存数据库七图和要求作者 CSV 的完整 InChIKey 完全一致的五图敏感性分析。阈值是测量分离的操作定义，近缘分子对共享配体。没有从这些数值推得 ΔG°。[原始测量、结构证据与全部连续分差](../reconstruction_controls_round/) · [作者论文](https://doi.org/10.1021/acs.jmedchem.9b00723)

## 源码、分阶段成本与复算

四个 CLI 的身份、SHA-256 及不同源码树见 comparison/builds.json。源码补丁、可取回的完整 Git 提交 bundle、独立全量编译与裸池复算见下面的搜索目录。五个原生默认和两种有限预算分别汇总。新实耗确认的八个种子–方向格中仅有一个达到冻结的四源 CPU 条件；该格保留三个重复的 CPU 和墙钟。独立全原子参考的制备、H 优化、打分和完整复合物核验有单独的成本统计。物理重排参考没有回写部署源码。历史驱动用名称 stable 和 candidate 表示各自当轮的角色；本轮首次复核误把 fork_structure 当时的 stable 行当成现生产，首格即因哈希不符终止，改用该档案中真实 1c672a8 对应的 candidate 行，随后全 20 格逐一通过。[源结果及初始中止日志](initial_fixture_check.log) · [固定与八种子完整分布](../search_reconstruction_round/) · [十方向同机分阶段实测](../search_reconstruction_round/profile/) · [同实耗核验](../reconstruction_controls_round/confirmation/) · [全原子物理参考及全部坐标](../physical_reference_round/)

从仓库根目录执行以下命令。verify.py 需要历史登记的 Python 依赖；引擎重跑另需相应四个 ELF。各子实验的 README 给出从源码重建和从配体图开始制备的完整命令。

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENMM_CPU_THREADS=1
D=benchmarks/landscape_reconstruction
python "$D/verify.py"
python "$D/replay.py" "$BASE_BINS" "$CANDIDATE"
python "$D/maps.py" run "$W/maps" "$OBSERVERS" "$W/map-work"
for arm in parent stable; do
  python "$D/common_energy.py" build "$arm" "$SOURCES/$arm" "$BASE_BINS/$arm" "$BOOST" "$W/map-bins/$arm"
done
python "$D/common_energy.py" run "$W/map-bins" "$W/energy-work" "$W/energy"
tar -xf "$D/inputs.tar.xz" -C "$W"
for family in KEAP1 USP7; do
  for arm in official parent stable; do
    python "$D/holdout.py" --expanded "$family" "$W/$family" run "$W/search-$family" "$arm" "$BASE_BINS/$arm/vina"
  done
  python "$D/holdout.py" --expanded "$family" "$W/$family" run "$W/search-$family" candidate "$CANDIDATE"
  python "$D/holdout.py" --expanded "$family" "$W/$family" collect "$W/search-$family" "$W/results-$family"
done
~~~

OBSERVERS 的构建脚本及 2 个期望二进制哈希位于 ../exhaustion_transition 与该目录的 results。maps.py 的 prior 是 b31e1ca 的真实提议源；它和 1c672a8 只在 monte_carlo.cpp 有源码差异。追加实验用实际 1c672a8 的观察器再次计算全部先前提议的 H。模型与梯度检查的重放归档含各步完整输入、坐标、目标值、梯度及返回端点；生产全长轨迹记录逐 worker 哈希，并保留确定性选择的逐步片段。
