# 哪一部分局优坐标适合用于下一次变异？

在相同的 Vina 评分、局优器和预算下，保留局优前的配体刚体位姿，同时携带已接受局优返回的内部扭转，八种子交叉对接的 Top-1 为 5.699 Å。该候选较轮前生产改善 0.587 Å，较全局优前起点恶化 0.254 Å，较官方和父版均恶化 1.569 Å。最接近实验的发布姿势也比全局优前起点差 0.506 Å。事前预测的覆盖收益在两组种子上均未出现。候选保留为实验源码。[事前方案](PROTOCOL.md) · [全部分布统计](comparison/summary.csv) · [逐格配对变化](comparison/paired.csv)

## 干预和源码

设刚体参数为根原子的平移及单位四元数，内部参数为配体扭转和存在时的柔性残基扭转。一次 hunt 从提议 x 返回 Q(x)。四臂均用 Q(x) 的实际能量判接受；每次接受后从 x 或 Q(x) 分别取两组坐标，组成下一次变异的起点。独立的副本参加第二次局优和归档，保存过程不会覆盖链上的 hunt 状态。冻结了同一 CLI 的 E/G 上限、变异幅度、输出名额、距离约束以及终排。输入/返回划分依赖 PDBQT 根的选择；是否改用几何中心作为刚体原点，这里没有实验。各固定结构均为单配体刚性受体。

| 下一次变异的刚体来源 | 内部来源 | 实际实现 |
|---|---|---|
| 提议输入 | 提议输入 | b31e1ca 普通 CLI |
| 提议输入 | hunt 返回 | 本轮事前选定候选，[GitHub 源码](https://github.com/HankerWu/fastdock-vina/commit/786349796ac46351896f1022d9b8076d971009f6) |
| hunt 返回 | 提议输入 | 反向控制，[GitHub 源码](https://github.com/HankerWu/fastdock-vina/commit/65ca5b18a1331dddc7c8855740395c2d02b71735) |
| hunt 返回 | hunt 返回 | 同一 b31e1ca 二进制启用 `--separate_hunt_chain` |

b31e1ca 的 src 树是 651fa120e1a7a406210df832d7f5c6817c3fe15e。两份 C++ 更改均以 b31e1ca 为直接父提交，仅修改 monte_carlo.cpp。实际全量编译的本地 Git 对象分别为 f10067d499cccabbbc05dfaedd596a9e6715b853 和 d3faa45bdf14c2264903f4a9047727b65f6ba4a8。它们与表中相应 GitHub 提交分别共用 src 树 f04ebd143779f5c399b421cfcc55b541cd9d635f 和 2c6a60fcdc5c1f552c9e50c26babe8c253b244de。源码包、差分、编译命令、编译日志、ELF 身份及版本输出均在本目录。采用优化后值指导全局搜索的依据可追溯至 Wales 和 Doye 的势能面变换；这里的有限局优和混合起点是优化启发式。混合构象的能量没有用来赋予其玻尔兹曼权重，轨迹计数不能换算成结合自由能。[原始论文](https://doi.org/10.1021/jp970984n)

## 相对上游及相对生产的表现

| Top-1 平均误差，Å | 官方 8eb4040 | 父版 05ec6ed | 生产 1c672a8 | 全部取输入 | 上轮已拒转移候选 | 本轮候选 |
|---|---:|---:|---:|---:|---:|---:|
| 旧种子交叉，20 格 | 2.863 | 2.863 | 5.405 | 3.187 | 2.681 | 3.706 |
| 另八枚已披露种子，80 格 | 4.130 | 4.130 | 6.286 | 5.445 | 5.122 | 5.699 |
| 固定自对接，20 格 | 6.794 | 6.794 | 6.792 | 5.914 | 6.284 | 6.833 |
| 完整原生默认，5 格 | 2.372 | 2.372 | 2.701 | 2.576 | 2.647 | 2.573 |
| 旧 CPU 标定得到的固定配额，20 格 | 4.709 | 2.536 | 3.890 | 2.532 | 2.435 | 2.850 |

历史官方默认有一格用事前规定的 900 秒补全，原 180 秒超时和补全结果分别统计。旧配额来自以往的机器标定，实际耗时的本轮比较见上层外检目录。官方、父版和轮前 Pro 的裸结果来自原实验已核对的相同源码、输入、种子及预算。两份历史研究候选用于机制比较。单种子十方向另运行了真实五源裸及阶段计时版；完整输入、制备身份和参考配准见[共同输入清单](../geometry_comparison/upstream/four_versions/inputs.json)。

八种子内，候选首姿四分位数为 2.343/5.458/8.133 Å，P90/P95 为 12.291/13.383 Å；46/80 大于 5 Å，12/80 大于 10 Å，没有空池。上游对应严重错姿数为 33/80 和 4/80，生产为 44/80 和 18/80。相对上游，Oracle 差 1.090 Å，Regret 差 0.479 Å。五个靶点的均值均落后上游；每次去掉一个靶点，剩余靶点等权均值差为 +1.372 至 +1.720 Å。相对生产的相应范围为 −1.150 至 +0.224 Å。共享受体和配体的种子不代表独立家族。[按靶敏感度](comparison/target_uncertainty.csv) · [固定格所有排名](fixed/ranks.csv) · [八种子所有排名](eight/ranks.csv)

## 因子分解及固定轨迹验证

| 面板/误差，Å | 都用输入 | 仅内部用返回 | 仅刚体用返回 | 都用返回 | 交互差 |
|---|---:|---:|---:|---:|---:|
| 旧两种子 Top-1 | 3.187 | 3.706 | 5.018 | 5.966 | +0.428 |
| 旧两种子 Oracle | 2.361 | 2.377 | 3.749 | 4.645 | +0.879 |
| 八种子 Top-1 | 5.445 | 5.699 | 6.750 | 5.628 | −1.375 |
| 八种子 Oracle | 3.941 | 4.447 | 5.808 | 5.032 | −1.282 |

交互差是“都用返回 − 仅刚体用返回 − 仅内部用返回 + 都用输入”。只携带返回态扭转在两个面板上均未改善覆盖；在八种子上，如果刚体已采用局优返回，携带返回态扭转却使 Top-1 从 6.750 改善至 5.628 Å。保存两块坐标的联合作用随面板变化。完整自由搜索的差距包含后续提议、接受、保存和排序反馈；这些数字没有测量某个物理刚度、扭转势或独立自由能贡献。[逐格四臂观测](comparison/factor_pairs.csv) · [含各阶段 E/G 和分靶条件效应](comparison/factor.csv)

固定父版实际变异与接受随机带以及各 worker 提议数，放开绝对坐标后，两混合臂在 120 个轨迹比较中有 116 个在第 2 个提议分叉，另外 4 个稍后分叉。下表各阶段取格内相对实验参考几何最近的姿势，再平均。反向控制初始提议的最近误差较小，在 hunt 之后却落后于候选；提议在晶体附近和局优能否送入近姿区，在此控件上是可区分的。核对父版随机带下的每一步后，把两个新臂的所有绝对提议也固定为父版真实值；120/120 条 worker 的 P/H/A/S 事件、双精度构象、能量、计数和坐标读出与同输入的全局优前控制逐字节一致，40/40 个发布池及三阶段计数亦一致。这样排除了给定绝对提议时混合回写直接改变局优器或终排的解释。该固定提议数诊断允许不同 E/G 消耗。[追加方案](TAPE_PROTOCOL.md) · [首次轨迹分叉](tape/audit/forks.csv) · [逐格阶段结果](tape/audit/stages.csv) · [原始轨迹哈希](tape/absolute.csv)

| 固定提议数及随机带，各格最近 RMSD 均值，Å | 提议 | hunt | 接受 | 第二次局优 | 发布 Oracle | Top-1 |
|---|---:|---:|---:|---:|---:|---:|
| 输入刚体、返回扭转 | 6.023 | 2.001 | 2.347 | 2.534 | 2.605 | 3.520 |
| 返回刚体、输入扭转 | 3.917 | 3.855 | 4.171 | 4.386 | 4.825 | 6.264 |

## 计算与重放

固定 65 格耗 280.840 CPU 秒、320.334 逐作业墙钟秒，峰值 63236 KiB；八种子分别为 23.220、35.906 秒和 62972 KiB。三阶段 E/G 总数分别为 66047283/84355/16568 及 2829226/62791/19166。固定轨迹诊断另用 23.580 CPU 秒，独立重算 716 个排名，最大偏差低于 1e−14 Å。对照的 80 个全局优后及 100 个反向混合格，另收集了共 1608 个排名。[每次 CPU、墙钟、峰值与 E/G](fixed/cells.csv)

单 CPU 的五源阶段时钟覆盖五个靶点的两个互换方向，种子 85231。50 对插桩/裸执行均与同臂冻结池逐字节相同。profile 目录中的角色名 transition 是沿用驱动赋给本轮候选的槽。候选十次裸执行总耗 2.550 CPU 秒、2.656 逐次墙钟秒、峰值 57912 KiB；计时版十次分别为 2.609 CPU 秒、2.698 逐次墙钟秒。仪器内读盘、建图准备、MC、池过滤、显式精修、终排报告及写出的 CPU 秒依次为 0.0730、1.2642、1.1602、0.0011、0.0687、0.0056、0.0039。阶段内存是边界累计高水位，完整进程峰值用 wait4 读取。共同解包、输入哈希和参考配准另耗 0.091 CPU 秒及 0.098 墙钟秒。化学制备沿用有独立哈希的冻结输入，历史制备成本见[原记录](../geometry_comparison/upstream/four_versions/preparation.json)。首次阶段计时启动早于固定 65 格收集完毕，读不到该清单，未运行任何引擎；清单落盘后重新启动，100 次均完成。[原始时钟、输入身份与命令](profile/manifest.json) · [逐阶段成本](profile/summary.csv)

从仓库根目录复算，使用 NumPy、SciPy、RDKit 和 Python 3.12。阶段诊断的绝对构象重复记录用同源轨迹哈希引用，[上轮无损原始轨迹](../exhaustion_transition/results/traces/) 可重建该内容。以下 W 是空工作目录，BOOST 是已安装的 Boost 1.83，PRE 是 b31e1ca 同树且经过哈希认证的裸 CLI。五源时钟重放时，STOCK 下是官方、父版和轮前原生引擎，PHASE 下四个旧观察器按 transition_profile 重建，另在同目录编译本轮候选观察器。

~~~sh
export OPENBLAS_NUM_THREADS=1
D=benchmarks/round_search_nov29
python "$D/analyze.py"
python "$D/check_tape.py"
python benchmarks/transition_profile/profile.py check "$D/profile" "$D/fixed"

for role in candidate converse; do
  git fetch "$D/$role.bundle" HEAD
  git worktree add --detach "$W/$role-src" FETCH_HEAD
  python "$D/build.py" "$W/$role-src" "$W/$role" "$BOOST" "$W/$role.json"
done
C="$W/candidate/vina"
python benchmarks/rebaseline_search/fixed.py preimage "$C" "$W/fixed" "$W/fixed-out"
python benchmarks/transition_validation/replay_streams.py "$C" "$W/eight" "$W/eight-out"
python "$D/run_controls.py" converse "$W/converse/vina" "$W/conv-run" "$W/conv-out"
python "$D/run_controls.py" quenched "$PRE" "$W/quench-run" "$W/quench-out"
python benchmarks/exhaustion_transition/build_observer.py prior "$W/candidate-src" "$W/candidate" "$W/obs/observe-internal" "$BOOST"
python benchmarks/exhaustion_transition/build_observer.py prior "$W/converse-src" "$W/converse" "$W/obs/observe-rigid" "$BOOST"
python "$D/tape.py" "$W/obs" "$W/tape-work" "$W/tape-out"
python benchmarks/transition_profile/profile.py build transition "$W/candidate-src" "$W/candidate/obj" "$BOOST" "$PHASE"
python benchmarks/transition_profile/profile.py run "$W/profile" "$W/profile-out" "$PHASE" "$STOCK" "$PRE" "$C" "$D/fixed" --core 6
~~~
