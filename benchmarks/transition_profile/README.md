# 首次回溯耗尽转移的实际阶段成本

同一批上运行官方 8eb4040、父版 05ec6ed、生产 1c672a8、上轮候选（src 651fa12）、本轮转移候选（src 78ff44e）。五个真实 ELF 各有原版及只增加读时钟与 /proc 的观测版。冻结十个交叉方向、种子 85231、CPU 6、三条轨迹、12,000 上限和九个发布位。轮换方向间的角色顺序和每格内的裸/观测顺序。50 对输出均逐字节匹配彼此和独立的固定面板原档。三种 Pro 的 E/G 由裸/观测两份原生日志各自重计；两上游裸 CLI 没有计数选项，其 E/G 引用同字节固定池的认证计数重放。[协议](PROTOCOL.md) · [50 个格的命令、对象哈希和收据](results/manifest.json) · [100 份原始日志及坐标](results/raw.tar.xz)

| 十方向合计 | 官方 | 父版 | 生产 | 上轮候选 | 本轮候选 |
|---|---:|---:|---:|---:|---:|
| 启动、解析与载入，CPU 秒 | 2.260 | 0.163 | 0.068 | 0.068 | 0.069 |
| 建图和 MC 前初始化，CPU 秒 | 6.429 | 2.902 | 1.189 | 1.184 | 1.243 |
| 全局 MC，CPU 秒 | 1.592 | 1.145 | 0.975 | 1.124 | 1.080 |
| 合并后筛池，CPU 秒 | 0.0009 | 0.0008 | 0.0018 | 0.0018 | 0.0012 |
| 显式精修及其收尾评分，CPU 秒 | 0.0949 | 0.0887 | 0.0490 | 0.0548 | 0.0518 |
| 终排和模式表，CPU 秒 | 0.0047 | 0.0045 | 0.0037 | 0.0041 | 0.0038 |
| 写出坐标，CPU 秒 | 0.0053 | 0.0046 | 0.0041 | 0.0043 | 0.0035 |
| 裸进程全程 CPU 秒 | 10.651 | 4.474 | 2.301 | 2.487 | 2.502 |
| 裸进程墙钟秒之和 | 10.655 | 4.479 | 2.304 | 2.490 | 2.505 |
| 首次 / 第二次 / 显式 E/G | 272272 / 88791 / 4090 | 272272 / 88791 / 4090 | 323970 / 36853 / 2437 | 343865 / 17522 / 2410 | 343542 / 17581 / 2326 |
| 进程在采样边界的最大 VmHWM，KiB | 558404 | 63772 | 24928 | 24940 | 24956 |

本轮相对生产在这十个格共多耗 0.201 裸 CPU 秒（+8.7%）；相对上轮多耗 0.014 秒（+0.6%）。单次同批对照的阶段钟与裸耗时存在波动；全部配对 E/G 与发布字节提供身份核查。观测边界从进程 main 入口到 PDBQT 写出，测到的是该阶段结束时以来的累积最高 RSS；包括装载、析构等在内的完整进程 wait4 时钟与 RSS 单列。全局 MC 内部两类局优的 E/G 均可分，两个阶段内部的 CPU 时间在这套观测边界内没有分别计时。[350 条阶段记录](results/stages.csv) · [各阶段总量](results/summary.csv) · [裸及观测全进程成本](results/processes.csv)

## 从沉积原件到程序输入

历史固定档包含原始 PDB/CCD、逐原子映射、制备好的 PDBQT 和制备日志。此前还有一次与冻结哈希完全相同的十受体、十配体重制备，逐作业 CPU 合计 22.817 秒、墙钟合计 22.904 秒，最高内存未记录。[同字节重制备收据](../geometry_comparison/upstream/four_versions/preparation.json)此次先取回冻结的 PDB/CCD，无网络下载，按原入口、原 ETKDG 种子和受体补原子流程从头处理全部十套。十个作业均成功，合计 **27.460 CPU 秒、27.575 墙钟秒**，最高 182904 KiB。每个作业的时钟起自 Python 进程启动，包含该结构的受体和配体化学制备、子进程和写出。单次共享原始输入解包不在此合计内。

可用环境使用 RDKit 2025.9.3、Meeko 0.7.1、Gemmi 0.7.4、OpenMM 8.6.1 和 PDBFixer 1.12.0，历史环境记录为 RDKit 2026.09.2、Meeko 0.8.0、Gemmi 0.7.5。本机重制备的 10 个受体和 10 个配体 PDBQT 均出现了序列化哈希差异。逐原子复核后，十个受体的序号、名字、位置、类型、数值电荷全部一致。十个配体的序号、名字、类型和数值电荷也一致，但坐标均发生变化。用既有串号对应、对重原子作刚体配准后，七个配体与原输入仍相差 0.975–3.596 Å，其余三个低于 0.001 Å。这是输入构象复现诊断；它没有使用受体框架晶体 RMSD 或等价映射来评价对接。历史同字节制备与本轮对接分别计时。两段跨环境，现有数据不能给出本机从同字节化学制备至发布的一次连续运行时钟。所有 100 次正式搜索均使用历史哈希验证的冻结输入。恢复并核对这些输入及配准参考用 0.088 CPU 秒、0.088 墙钟秒，为五臂共享、一次支付的成本。[重制备逐作业身份、成本及状态](results/chemistry.json) · [制备输出及原始日志](results/chemistry.tar.xz) · [逐输入化学字段核验](results/chemical_identity.csv)

## 复算

从仓库根目录离线检查所有裸/观测输出、阶段计数、时钟、化学制备产物及哈希。原始包和本轮对照通过相对路径取得。

~~~sh
export OPENBLAS_NUM_THREADS=1
D=benchmarks/transition_profile
python "$D/profile.py" check
python "$D/check_chemistry.py"
~~~

完整重放先按 transition_round 和 rebaseline_search 的说明备齐五套裸引擎和对象。STOCK 包含 gate_cost/build.py 构建的前三臂。PREVIOUS 和 CANDIDATE 各包含已核对的 source/ 和 build/{obj,vina}。以下工作目录须全新。

~~~sh
W=$(mktemp -d)
for role in official parent stable; do
  python "$D/profile.py" build "$role" "$STOCK/$role-source" "$STOCK/$role/obj" "$BOOST_PREFIX" "$W/observers"
done
python "$D/profile.py" build research "$PREVIOUS/source" "$PREVIOUS/build/obj" "$BOOST_PREFIX" "$W/observers"
python "$D/profile.py" build transition "$CANDIDATE/source" "$CANDIDATE/build/obj" "$BOOST_PREFIX" "$W/observers"
python "$D/profile.py" run "$W/docking" "$W/results" "$W/observers" "$STOCK" "$PREVIOUS/build/vina" "$CANDIDATE/build/vina" benchmarks/transition_validation/fixed --core 6
OPENMM_CPU_THREADS=1 python "$D/prepare.py" "$W/chem" "$W/results"
python "$D/check_chemistry.py" "$W/results" --write
~~~
