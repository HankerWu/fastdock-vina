# 差分进化能否在固定评分和计算预算下找到更好的结合盆地？

五靶双向交叉对接的八枚历史种子上，新搜索器的首姿平均误差为 2.978 Å，官方和父版均为 4.130 Å，轮前 Pro 为 6.286 Å。独立重抽整个构象的控制为 3.614 Å。换到旧两枚种子和五个原生默认作业，两个上游都排在新候选前面。八种子的种子数增加了对同一批结构随机性的认识，独立蛋白家族的数量仍是五个。[事前登记](PROTOCOL.md) · [四源逐格结果和分靶不确定性](comparison/)

![历史八种子交叉格的首姿误差经验分布及默认搜索中各个种群的直径变化](search_geometry.png)

左图横轴为受体系内、化学对称校正的首姿重原子 RMSD，纵轴为 5 个靶点 × 2 个方向 × 8 枚种子中误差不超过该值的比例。官方和父版的 80 个点逐格相等，共用一条线。右图每条浅色线为 5 个默认格各 8 条轨迹之一，纵轴取 8 个成员间 28 对固定原子身份 RMSD 的最大值。深线为 40 条轨迹共同记录时刻的中位数，圆点为各轨迹终点。零及所有低于 10⁻¹² Å 的数值合并显示在下界，原始数值保存在 [checkpoints.csv](spread/checkpoints.csv)。[绘图脚本](figure.py)

## 研究实现

在生产 1c672a8 的单配体、刚性受体通常执行路径上，每个 worker 维护八个独立初始化的配体。三个仍存活、且不同于被替换槽的供体以无放回抽样产生。设其刚体根位置、方向、各键扭转分别为 t、R、φ。若供体编号为 a、b、c，则新位置为 tₐ + (tᵦ − t𝒸)/2，根位置在盒壁镜像折回。新方向为 exp[log(Rᵦ R𝒸⁻¹)/2]Rₐ，归一化相对四元数并取标量非负的代表。每个新扭转为 φₐ + wrap(φᵦ − φ𝒸)/2，结果映射回周期区间。三个动作共享供体，因此同一对盆地在实验室系的位移、旋转和内部几何差同时进入提议。初始八槽用原程序的均匀盒、随机均匀取向和周期扭转采样。新提议经稳定版 hunt 局优，按该槽的真实 hunt 能量贪心替换，循环遍历槽。保留触发第二次局优的容量/最佳值规则，保存时优化独立副本。原显式受体精修、排序和输出继续负责最后的发布池。各槽占用密度不能解释为平衡概率。

八槽和差分比例 1/2 为冻结设计；小种群、无交叉、异步替换与相同的局优共同组成这个特定算法。缺少家族调参或目标标签。方向使用主对数，旋转角恰为 π 的轴符号依赖所选代表。平移使用 PDBQT 根坐标，方向在实验室固定系相减，故根选择和配体内对称性仍影响提议。多配体、柔性受体和指定旧式变异选项回到旧搜索路径。复原参见 [候选补丁](candidate.patch)、[候选构建身份](candidate-build.json) 与 [独立重抽消融](redraw.patch)。

差分进化见 [Storn 与 Price](https://doi.org/10.1023/A:1008202821328)。MolDock 已将差分进化与口袋识别和另一套评分耦合，Rosetta GALigandDock 同时重建了力场与种群协议；本实验选择冻结评分和局优，以量化联合提议对有限预算的独立价值。这里没有复刻上述引擎。[MolDock](https://doi.org/10.1021/jm051197e) · [GALigandDock](https://doi.org/10.1021/acs.jctc.0c01184)

## 盲搜与消融

|已披露结构面板，首姿均值 Å|官方|父版|轮前 Pro|差分候选|均匀重抽|
|---|---:|---:|---:|---:|---:|
|五靶八枚种子，80 格|4.130|4.130|6.286|2.978|3.614|
|旧两种子互换，20 格|2.863|2.863|5.405|2.929|—|
|固定同晶，20 格|6.794|6.794|6.792|6.003|—|
|固定原生默认，5 格含独立补全|2.372|2.372|2.701|2.764|—|
|历史 CPU 标定配额，20 格|4.709|2.536|3.890|2.697|—|
|既有九靶互换，36 格|3.961|3.961|5.739|3.986|—|
|另列 DPP4 互换，16 格|6.928|6.928|8.873|8.186|—|

八种子候选 Top-1 四分位数为 0.917/2.357/5.052 Å，P90/P95 为 6.784/7.166 Å。>5 Å 依次为 33/33/44/21/23，>10 Å 为 4/4/18/0/1；该面板无空池。候选 Best@5、发布池 Oracle、Regret 为 2.367、2.330、0.648 Å，均匀重抽为 2.716、2.691、0.923 Å。候选减父版的 Top-1 差在五靶分别为 −2.711 至 −0.130 Å；逐次去掉一个靶点，剩余靶点平均的差为 −1.408 至 −0.762 Å。重抽与差分采用相同初始种群、存活者规则和名义预算，后续看到的绝对起点以及第二局优获得的 E/G 会随算法改变。旧两种子 ESR1 互换的候选 Oracle 从上游 2.153 降到 0.796 Å，Top-1 却从 3.637 升至 3.828 Å。旧有 DPP4、ADRB2、XIAP、KIF11、PDE6D、BCL2L1、NUDT1 的各项结果和制备排除保留原分母。[历史分面及原始输出](disclosed/) · [原完整连续分布和配对](comparison/) · [八种子所有发布坐标](eight/)

固定 65 格的候选总耗 54.630 CPU s，逐进程墙钟累加 94.656 s，峰值 63,244 KiB；hunt/二次局优/显式精修分别 17,226,292/265,600/15,778 次 E/G。八种子候选的对应数字为 21.758 CPU s、41.425 s、62,988 KiB 和 2,670,877/211,767/19,716。这里复用已经核验哈希的冻结制备；原化学制备与建图时钟见既有清单。旧标定配额和此表墙钟不能作为本机实际成本已经匹配的依据。候选两个独立的干净全量构建产生相同 SHA-256，重复执行的 80 个池、全部 719 个排名以及三个阶段的 E/G 均相同。另从发布 PDBQT 独立读取、按实验坐标及化学对称参考进行绝对坐标复算，225 个原实验共 2,012 个发布排名，最大偏差低于 9×10⁻¹⁵ Å。[干净重建](clean-build.json) · [完整重跑](clean-eight/) · [固定输入、制备与配准](../geometry_comparison/upstream/four_versions/inputs.json)

## 原生默认的尾段发生种群塌缩

看到默认与低预算结果的差别后，追加只读观察器，在初始化完成、之后的 2 的整次幂及最后一个提议后检查八个槽。在工作模型的独立副本取重原子，计算八成员所有 28 对在受体系、固定原子身份下的 Cartesian RMS 距离。表中“直径”取 28 对的最大值，再对各 worker 取中位数。它衡量同一族群个体的分散程度，与比较实验真值的化学对称校正 RMSD 定义不同。15 个观察进程均复现裸候选的整个发布池哈希与 E/G。[观察补丁](spread.patch) · [逐 worker 时序](spread/checkpoints.csv)

|取样时刻|原生默认，40 workers|名义预算，30 workers|
|---|---:|---:|
|初始化完成，8 个提议|26.150 Å|26.573 Å|
|64 个提议|7.366 Å|7.188 Å|
|256 个提议|0.01990 Å|0.00364 Å（24 个到达）|
|最后一个提议|6.98×10⁻¹⁶ Å|4.15×10⁻⁷ Å|

原生默认全部 40 条轨迹最终直径小于 7.83×10⁻¹³ Å，名义预算 30 条中有 23 条低于 0.01 Å。种群几何收缩后，供体差分趋零，下一次提议几乎回到同一构象；一次局优还可继续移动它，但尾段不能依靠供体间已消失的几何差异重新产生多样性。该观测直接支持处理种群收缩，且尚未量化它解释了多少预测误差。最有区分力的后续实验是在相同剩余 E/G 下，把检测到塌缩后的工作随机分配给继续原种群、全新独立种群或外部异族供体，同时记录新盆地与实际发布改善。当前证据不足以把候选晋级为生产算法。

## 真实程序阶段及可用入口

同机固定逻辑核对五靶双向、种子 85231 分别执行裸引擎和只计时引擎。检验四个正式对照及额外历史 b31e1ca，共 100 次单 CPU 执行、50 对池哈希和 350 个内部阶段时钟。表中为每个引擎十方向 CPU 秒之和，完整墙钟、阶段边界累计内存与每个进程的完整峰值另存。两上游缺少原生阶段 E/G 输出，其 E/G 使用既有独立计数器在同池上的认证值。[每次输入、命令与输出证据](profile/manifest.json) · [阶段与进程成本](profile/)

|阶段|官方|父版|生产|差分候选|
|---|---:|---:|---:|---:|
|启动与输入|2.3460|0.1593|0.0703|0.0694|
|建图及搜索初始化|5.9791|2.8632|1.2037|1.1666|
|全局搜索，含两种局优|1.6234|1.0996|0.9308|0.9952|
|收集合并后筛池|0.0008|0.0008|0.0008|0.0008|
|显式精修和收尾评分|0.0995|0.0888|0.0479|0.0583|
|终排与输出表|0.0048|0.0045|0.0035|0.0038|
|写出坐标|0.0062|0.0046|0.0041|0.0033|
|裸执行全程|10.8359|4.3228|2.4759|2.3635|

差分候选裸执行累计墙钟 2.3800 s，峰值 57,776 KiB，三个阶段的 E/G 为 334,854/25,542/2,646。共同输入解包、哈希、配准另外耗费 0.07993 CPU s，历史化学制备成本见此前 [逐作业重制备](../transition_profile/README.md)。该十方向、单种子的同预算计时与其他种子的实际成本匹配试验分别报告。

在 EPAS1 的 4GHI→5TBM 上，用轮前、候选裸、候选带种群观察器三种实际程序从同一起点执行七种选项，一共 21 个进程。默认三个 worker 全部使用种群搜索。单独显式指定 `--separate_hunt_chain`、`--rigid_reorientation mixed`、`--rigid_reorientation centered` 或 `--balanced_torsion_search` 时，三个 worker 都回到旧搜索，发布池分别与生产版逐字节一致。`--pocket_start_radius 2.0` 与 `--prepared_torsion_starts` 各仅在第 2 个 worker 触发原版专用起点，执行该旧路径的阶段计数与生产相同，第 1 和第 3 个 worker 使用种群搜索。观察器和裸候选在全部七种选项上产生相同的池。[原始 CLI、日志和坐标](routing/)

源代码的分派只检查配体/柔性残基数和上述搜索选项，温度与单链变异幅度在种群算法中没有定义或使用。刚性单配体的 Vinardo、AD4 和其他定制评分或地图也可能进入种群代码，后处理开关依然通过原有的显式精修、归档或排序代码。它们的准确性和全部组合兼容性尚未验证。配体打分和单姿势局优 CLI 本身不经过全局搜索器。研究候选在默认状态下没有新增参数或引擎标签，当前依靠可复核二进制哈希及观察器确认实际路径。

## 复算

从仓库根目录运行。W 为新工作目录，BOOST 为 Boost 1.83 安装前缀；Python 环境需要 NumPy、SciPy、RDKit。原始二进制哈希的重建使用 GCC 14.2、文件前缀映射和原构建收据里的 Boost 运行库路径。

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
D=benchmarks/search_reconstruction_round
python "$D/analyze.py"
python "$D/spread.py" check
python "$D/routing.py" check
python benchmarks/transition_profile/profile.py check "$D/profile" "$D/fixed"
python "$D/regression_history.py" check
for role in candidate redraw spread; do
  git fetch "$D/$role.bundle" HEAD
  git worktree add --detach "$W/$role-src" FETCH_HEAD
  python benchmarks/round_search_nov29/build.py "$W/$role-src" "$W/$role" "$BOOST" "$W/$role.json"
done
python benchmarks/rebaseline_search/fixed.py preimage "$W/candidate/vina" "$W/fixed" "$W/fixed-out"
python benchmarks/transition_validation/replay_streams.py "$W/candidate/vina" "$W/eight" "$W/eight-out"
python benchmarks/transition_validation/replay_streams.py "$W/redraw/vina" "$W/redraw" "$W/redraw-out"
python "$D/spread.py" run "$W/spread/vina" "$W/spread-run" "$W/spread-out"
python "$D/regression_history.py" run "$W/disclosed-run" "$W/candidate/vina" --output-root "$W"
~~~

候选源提交 c94f3c0a91f5faa29619ba016cace9dbb8aa3070，src 树 44b20c298cb2426225ae0081058f7d4be6b16fa2，生效二进制 SHA-256 456baf10ee08b43898ac8ba7a68a4560dc6820ac5d5b6e06af0e6d2444a6892c。均匀重抽和观察器的来源与二进制分别见同名 bundle 与构建收据。只读后处理初次读取进度星号紧邻的首行时漏识别 worker，修正解析后从已存完整日志重新计算。既有 KIF11/PDE6D 输入初次加载出现同名 Python 模块冲突，两组均在启动对接前退出，换为显式模块路径后完成并保留原制备排除。

若需重建阶段时钟，按 [计时器构建说明](../transition_profile/README.md) 在 PHASE 目录备齐官方、父版、生产和历史 b31e1ca 的计时器及 STOCK 原程序，PRE 为该历史裸二进制。新增候选使用上述干净构建。

~~~sh
python benchmarks/transition_profile/profile.py build transition "$W/candidate-src" "$W/candidate/obj" "$BOOST" "$PHASE"
python benchmarks/transition_profile/profile.py run "$W/phase-work" "$W/phase-out" "$PHASE" "$STOCK" "$PRE" "$W/candidate/vina" "$D/fixed" --core 2
python "$D/routing.py" run "$W/route-work" "$W/route-out" "$STOCK/stable/vina" "$W/candidate/vina" "$W/spread/vina"
~~~
