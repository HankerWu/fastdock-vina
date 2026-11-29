# 四份真实源码的分阶段成本

在固定的十个交叉方向各取同一枚历史种子 85231，总共运行 40 个裸 CLI 和 40 个只增加时钟及内存观测的 CLI。每个进程均以一个工作线程固定到逻辑 CPU 6。实际的官方、父版、部署版与研究候选分别为 8eb4040、05ec6ed、1c672a8、66e6169，沿用每条轨迹 12,000 E/G 上限、三条轨迹及九个发布位。四十格的观测版、裸版和原基准的 PDBQT 散列逐格相同。注入的两处编译单元、所有未替换对象的摘要、编译命令及每个 ELF 的身份均在收据中。[逐进程命令及身份](results/run_manifest.json) · [全部原始坐标和日志](results/raw.tar.xz)

| 十方向合计（进程 CPU 秒） | 官方 | 父版 | 部署 | 候选 |
|---|---:|---:|---:|---:|
| CLI、参数、受体和配体读入/初始化 | 2.128 | 0.162 | 0.069 | 0.068 |
| 建图及 MC 调度前初始化 | 5.862 | 2.952 | 1.179 | 1.171 |
| 全局 MC，包括两次网格局优和跨轨迹合并 | 1.495 | 1.259 | 0.930 | 1.176 |
| MC 后筛池，到显式精修入口 | 0.00118 | 0.00093 | 0.00078 | 0.00582 |
| 显式受体精修及其每姿势收尾重评分 | 0.0980 | 0.1023 | 0.0478 | 0.0619 |
| 最终排序、原生分数和模式表输出 | 0.00475 | 0.00505 | 0.00355 | 0.00649 |
| PDBQT 写出 | 0.00541 | 0.00746 | 0.00321 | 0.00569 |
| 各进程阶段边界的最大累积 VmHWM (KiB) | 558,468 | 63,780 | 24,856 | 24,840 |
| 裸 CLI 整个进程 CPU 秒 | 11.677 | 4.214 | 2.299 | 2.453 |
| 裸 CLI 逐作业墙钟秒 | 11.788 | 4.245 | 2.307 | 2.489 |

候选增加的 MC 时间和较少的第二局优 E/G 可以同时出现。十格的首轮/第二/显式联合求值次数分别为官方及父版各 272,272 / 88,791 / 4,090，部署 323,970 / 36,853 / 2,437，候选 343,865 / 17,522 / 2,410。官方/父版用历史同发布字节的已认证计数器重放，其余用对应原生计数。每一种求值不保证有相同耗时，一次实际运行还包含原子建模、邻域查询、图和候选处理。[各格阶段 CPU/墙钟及累积内存高水位](results/stages.csv) · [全部七个阶段统计](results/summary.csv) · [事前协议](PROTOCOL.md)

阶段时间来自相邻源位置的 CLOCK_PROCESS_CPUTIME_ID 与 CLOCK_MONOTONIC 差，包含少量打点开销。四版均在整个单配体初始化返回后结束第一段，在进入 XS 的 parallel_mc 前结束第二段，因此实际延迟生成的网格也被计入。每个 PDBQT 均有输出，显式精修段包含各姿势的坐标处理及精修收尾的受体和内能求值。终排段到调用 write_poses 前结束。从 main 入口到写出结束的区间不包括动态装载或析构。VmHWM 读取自该进程的 /proc/self/status，是执行至所述边界的累积最高值，不能差分得到各段内存占用。完整进程的 wait4 数值另存。一次交错执行的裸/观测 CPU 有上下波动，例如官方的总 CPU 分别为 11.677 和 9.789 秒，不用于估计打点的净加速或等实耗优势。前瞻等实耗标定另见[独立标定](../expanded_cost/)。

从干净检出可直接读原档验证 80 个进程、40 个原始参考池、280 条阶段记录、逐阶段原始时钟和累计表。

```sh
D=benchmarks/rebaseline_validation/profile
OPENBLAS_NUM_THREADS=1 python "$D/run.py" check "$D/results"
```

重建时先按 gate_cost/build.py 准备三份裸引擎和对象，按 rebaseline_search/rebuild.py 取得研究候选及对象，复用原构建编译器和 Boost 前缀。STOCK_ROOT 目录应含 official-source、parent-source、stable-source 和同角色的 binary/obj（例如 `$STOCK_ROOT/stable/vina` 和 `$STOCK_ROOT/stable/obj/`）。工作和结果目录必须全新。切换机器时需选择可用的单个逻辑核。

```sh
for role in official parent stable; do
    python "$D/build.py" "$role" "$STOCK_ROOT/$role-source" "$STOCK_ROOT/$role/obj" "$BOOST_PREFIX" "$WORK/observers"
done
python "$D/build.py" research "$CANDIDATE_SOURCE" "$CANDIDATE_BUILD/obj" "$BOOST_PREFIX" "$WORK/observers"
OPENBLAS_NUM_THREADS=1 python "$D/run.py" run "$WORK/trial" "$WORK/results" "$WORK/observers" "$STOCK_ROOT" "$CANDIDATE_BUILD/vina" --core 6
```
