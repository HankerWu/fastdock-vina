# 固定结构发布复现与前瞻配时

从正式源码重新构建的官方 Vina v1.2.7、首次 Pro 父版、轮前生产 Pro 的二进制 SHA-256 均与各自登记值逐字节一致。新编译的 `--version`、`--help` 和 `--help_advanced` 输出也逐字节复现。三份构建都使用 GCC 14.2.0 和相同的动态 Boost 1.83。这里的 stable 是含第十试步长缩短的现生产源码。当前配时专门测量三份基线的可比性。[源码、构建命令、ELF 和帮助散列](builds/) · [全部 CLI 默认参数](../fork_structure/builds.json) · [事前方案](../gate_round/PROTOCOL.md)

## 重跑 65 个固定发布池

现生产版 65/65 格发布，569 个模式，逐格 PDBQT 及五类阶段计数与 fork_structure 的发布坐标相同。独立的坐标解析和配准实现复算全部模式，最大 RMSD 差 7.99×10⁻¹⁵ Å。逐格命令保留在原始归档，固定 cap 的 40 格、按历史实耗分配 cap 的 20 格、只指定单线程及种子的算法默认 5 格均已实际执行。归档有每格全部分数、坐标、状态和资源记录。[逐格](fixed/cells.csv) · [逐模式](fixed/ranks.csv) · [原始命令、日志、坐标](fixed/raw.tar.xz) · [独立复算](fixed/independent_coordinates.json)

| 条件 | 格数 | 首姿均值，Å | Q1 | 中位数 | Q3 | P90 | P95 | Best@5 | Oracle | Regret | >5 Å |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 固定交叉 | 20 | 5.405 | 0.968 | 5.432 | 7.081 | 12.030 | 13.811 | 4.315 | 3.959 | 1.446 | 11 |
| 固定同晶 | 20 | 6.792 | 5.118 | 6.997 | 8.596 | 9.563 | 10.976 | 5.394 | 5.140 | 1.652 | 17 |
| 历史成本分配 | 20 | 3.891 | 0.993 | 2.280 | 4.522 | 12.010 | 13.178 | 2.995 | 2.968 | 0.923 | 5 |
| 原生默认 | 5 | 2.701 | 1.038 | 2.892 | 3.876 | 5.224 | 5.224 | 1.485 | 1.270 | 1.431 | 1 |

官方与父版的固定交叉平均均为 2.863 Å，原生默认均为 2.372 Å。现生产的累计首姿差分别为 +2.542 Å 和 +0.329 Å。固定交叉 P95 高于官方与父版 7.945 Å。历史成本分配组官方、父版首姿为 4.709、2.536 Å，涉及不同实际计算量。四份有独立源码身份的历史对照仍可逐格复算，包括紧邻第十试变更前的生产版。引用原表时，原表中的 candidate 对应本次重新构建的 stable；原表中的 stable 是其前身。[各靶点四源完整分布](../fork_structure/fixed/summary.csv) · [各方向与配对增减](../fork_structure/fixed/by_direction.csv) · [逐格连续差](../fork_structure/fixed/paired.csv)

此轮 65 格共用 125.857 CPU 秒，三进程执行阶段墙钟 44.392 秒，各子作业墙钟合计 127.003 秒，单作业峰值 63,404 KiB。hunt、第二次局优、显式精修的评估分别为 37,237,264、389,280、15,511 次，显式精修调用 585 次。公用制备文件的展开、哈希和评价参考恢复另用 0.099 CPU 秒。对接进程包含读入制备文件、制图、搜索、精修、终排及写出；化学制备沿用已归档冻结输入。[实耗](fixed/resources.json) · [输入及哈希](../geometry_comparison/upstream/four_versions/inputs.json)

## 重复计时与可达性

从上一轮四份源码已测区间冻结两方向目标 2.479 和 2.939 CPU 秒。新机使用同一组经校验的实际 ELF，所有实验进程单线程、串行固定在逻辑核 8。同一 seed 做顺序和逆序两遍，其他本轮工作使用其余核心。保存了每个测量前后的 CPU8 计数与系统负载；虚拟机外部负载和时钟频率不可控。[计划](PLAN.md) · [逐运行负载](references/load.json)

| 方向 | 角色 | 3k 预算的 CPU 中位秒 | 12k | 120k | 冻结目标秒 |
|---|---|---:|---:|---:|---:|
| 1FKG → 1FKH | 官方 | 1.591 | 1.226 | 4.108 | 2.479 |
| | 父版 | 0.318 | 0.507 | 2.166 | 2.479 |
| | 轮前生产 | 0.156 | 0.286 | 1.740 | 2.479 |
| 1FKH → 1FKG | 官方 | 1.031 | 1.390 | 4.014 | 2.939 |
| | 父版 | 0.285 | 0.420 | 2.169 | 2.939 |
| | 轮前生产 | 0.160 | 0.247 | 1.641 | 2.939 |

36 次标定全部完成。18/18 对发布文件相同，13/18 对的 CPU 最大／最小比 ≤1.25；最大比值 2.390。当前父版与轮前生产的三个实测预算均在两方向目标以下；正向官方三个中位数还违反单调性。两方向均未满足事先要求的所有条件。可插值 0/2，同种子验证 0/2，独立种子实测确认 0/2。独立的连续几何复算覆盖全部 324 个模式。标定共用 46.906 CPU 秒、47.880 秒子进程墙钟合计，单作业峰值 507,260 KiB。[每一对耗时和身份](references/repeats.csv) · [逐方向排除](references/decisions.json) · [原始坐标、命令和日志](references/raw.tar.xz) · [各阶段计数与实际资源](references/cells.csv)

相同机器上另用独立发现种子、验证种子和四份历史源码建立成本区间。两个实验分别保留原分母。[四源同机桥接及其原始数据](bridge/)

## 复算

从仓库根目录执行。首次编译前，按仓库既有构建收据准备 GCC 14.2.0、Debian Boost 1.83.0-4.2 头文件和共享库。复现历史 ELF 要求 `/tmp/fastdock-ache-tools/boost/include` 和 `lib`，其中 lib 放置上述 Boost 的共享库及无版本名符号链接；仅有动态库时仓库工具会选择与历史相同的链接方式。构建程序在导出的源码目录注入历史路径映射以复现编译时路径。下面的工作目录应为空闲的新路径。时间会随机器改变。

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
D=benchmarks/gate_cost
python benchmarks/cumulative/source/verify.py
python "$D/fixed.py" verify "$D/fixed"
python "$D/timing.py" verify "$D/references"

for arm in official parent stable; do
  taskset -c 0-7 python "$D/build.py" "$arm" "$WORK/build" /tmp/fastdock-ache-tools/boost "$WORK/build-receipts" --jobs 2
done
taskset -c 0-5 python "$D/fixed.py" run "$WORK/build/stable/vina" "$WORK/fixed-run" "$WORK/fixed-results" --jobs 3
python "$D/fixed.py" verify "$WORK/fixed-results"
python "$D/timing.py" run "$WORK/build" "$WORK/cost-run" "$WORK/cost-results"
python "$D/timing.py" verify "$WORK/cost-results"
```
