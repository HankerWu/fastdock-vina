# 用独立种子验证四份源码的同机成本交集

在固定逻辑核 8 上串行执行官方、首次 Pro 父版、生产前身 0449b1d 和现部署 1c672a8。发现种子 74319 的两次端点测量在 1FKH→1FKG 有共同可达区间 [1.078096, 1.671545] CPU 秒，几何中点为 1.342418 秒。独立验证种子 74323 的交集仍覆盖该目标，但官方两种预算的重复 CPU 比均超过事前阈值。根据顺序判据，两个方向均在实际预算插值前停止。此实验保留了先前固定绝对目标的 [0/2 独立确认结果](../references/decisions.json)。[事前计划](PLAN.md) · [四个提交、源码树和实际 ELF](results/context.json)

| 方向 | 74319：所有低预算的最大 CPU 秒 | 74319：所有高预算的最小 CPU 秒 | 冻结目标，秒 | 74323 的共同区间，秒 | 验证重复合格 |
|---|---:|---:|---:|---|---:|
| 1FKG → 1FKH | 2.036765 | 1.746645 | 无交集 | 未进入 | — |
| 1FKH → 1FKG | 1.078096 | 1.671545 | 1.342418 | [1.221017, 1.665107] | 6/8 |

发现阶段两方向合计 16 对重复，16/16 的发布文件一致，14/16 的 CPU 比 ≤1.25。反向验证时 8/8 对发布文件一致，官方 3k 的两次 CPU 为 0.902771 和 1.221017 秒，比值 1.353；120k 为 4.046888 和 5.172146 秒，比值 1.278。父版、生产前身和生产版的两种预算均重复达标。得到同机候选成本交集 1/2，验证重复性和区间同时通过 0/2，达到同种子插值执行 0/2，进入独立种子 93529 确认 0/2。四源相近实际成本的独立效应量仍缺少配对观测。[发现原始值](results/discovery.json) · [验证原始值与排除理由](results/validation.json) · [插值](results/interpolation.json) · [确认](results/confirmation.json)

全部 48 个作业均发布，累计 72.196 CPU 秒，逐作业墙钟合计 73.721 秒，最大单作业 RSS 507,264 KiB。独立解析 426 个发布模式，连续对称校正 RMSD 最大差 7.11×10⁻¹⁵ Å。各行保留原始坐标、对接参数、阶段评估数及负载。[逐格测量](results/cells.csv) · [全部模式及得分](results/ranks.csv) · [原始命令、日志、坐标](results/raw.tar.xz) · [负载](results/load.json) · [独立复算](results/independent_coordinates.json)

从根目录复算或重新执行。构建前三份基线的步骤见[上级说明](../README.md)。前身编译也需要与其历史记录完全相同的 ELF。每次实际重新计时都会依据该次的机器实耗独立判定。

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
D=benchmarks/gate_cost
python "$D/bridge/bridge.py" verify "$D/bridge/results"
taskset -c 0-7 python "$D/build.py" predecessor "$WORK/build" /tmp/fastdock-ache-tools/boost "$WORK/build-receipts" --jobs 2
python "$D/bridge/bridge.py" run "$WORK/build" "$WORK/local-cost-run" "$WORK/local-cost-results"
python "$D/bridge/bridge.py" verify "$WORK/local-cost-results"
```
