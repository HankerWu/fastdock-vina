# 4LRH 四源码整进程 CPU 校准

已揭盲的 FOLR1 叶酸同源重对接。四个可执行文件在相同受体、配体、26 Å 盒、穷尽度 3、1 线程、最多 9 个输出、100 分值窗口中运行。官方 v1.2.7、原始 FastDock、轮前生产 Pro 使用各自原生搜索；候选 Pro 显式启用 Halton。公开的预设规则先用独立训练种子估计四者可达时间区间，再在同一个目标上确定每条轨迹的评估上限。各臂的启动/建图、搜索、显式精修及打印都计入实际进程 CPU。训练、先导及确认的全部原始进程均保留；每个同种子的三次计时只构成一项结构观测。

| 执行路径 | 源码身份 | 可执行文件 SHA256 前缀 |
|---|---|---|
| 官方 AutoDock Vina v1.2.7 | 8eb40404f4f45608acb3b01427587ac049f27c1f | 1eadadbc14e0 |
| 原始 FastDock | 05ec6ed580999d9c541664673c6dfe46b89be0f5 | 0c1f72d4c2dd |
| 轮前生产 Pro | 17fceb801a578d7d6cdfe5103bdd03c081263f80 | 7e4628dbde38 |
| Halton 候选 | b3c5e4696f62319a0bf4e59b252b61298bfda8c3 | e91675e145b7 |

24 个训练进程形成共同 CPU 区间 [3.6131, 6.1708] 秒。固定目标 **4.721835 秒**。4 次独立于确认的先导测量后，官方、父版、轮前 Pro、Halton 的确认上限分别为 61,850 / 257,917 / 310,330 / 401,315。全部实验保留共同穷尽度 3。

**独立确认符合四方实耗要求的种子为 0/2。** 下表为全部两种子的首姿 / 池内 Oracle，单位 Å。结构是同一组可复算坐标，效应是否能计入实耗配平取决于该种子的所有门槛。

| 种子 | 官方 | 原始 FastDock | 轮前 Pro | Halton | 六对 CPU 比范围 | 合格 |
|---|---:|---:|---:|---:|---:|---|
| 671117 | 11.284 / 5.558 | 11.284 / 10.628 | 0.983 / 0.983 | 12.721 / 12.721 | 0.899–1.701 | 否 |
| 671129 | 3.627 / 2.105 | 3.627 / 2.105 | 2.730 / 2.730 | 14.683 / 14.683 | 0.772–1.455 | 否 |

种子 671117 的官方三次 CPU 秒为 2.976、4.012、4.751；其最大/最小比 1.597。四臂同种子池重复一致：是。不合格门槛记录为 repeat_stability, within_target, all_six_pairs。

种子 671129 的官方三次 CPU 秒为 5.556、3.387、4.134；其最大/最小比 1.640。四臂同种子池重复一致：是。不合格门槛记录为 repeat_stability, within_target, all_six_pairs。

上述单例的两次四方对照均不能进入相近实际计算成本下的配对效应量。固定类机型和逻辑核不能消除宿主争用、CPU 频率或运行时负载差异；数据不足以分辨这些因素各自的影响。先前独立的生产 Pro/Halton 两臂实验保留其 2/2 合格分母。

## 各阶段实际开销

| 阶段 | 进程数 | 累计 CPU 秒 | 墙钟秒之和 | 每进程最高 RSS（KiB） |
|---|---:|---:|---:|---:|
| train | 24 | 97.640 | 158.588 | 590,556 |
| pilot | 4 | 16.723 | 21.229 | 590,512 |
| confirm | 24 | 109.245 | 137.802 | 590,556 |

确认阶段各 6 个生产与候选进程的 hunt、second、explicit 原生 evals 累计分别为 5,572,494/13,929/876 和 3,613,290/3,610,599/1,080。官方及原始父版的原生输出缺少同定义的搜索阶段计数，标为缺测；实际 CPU 与墙钟对四者均有计量。

## 精确复算

原始输入由 `benchmarks/diverse100/holdout_round/inputs/inputs.tar.xz` 提供。独立复核只使用 Python 标准库，读取原始 log/PDBQT、wait4 进程时间和有限的化学对称映射，重新算出每个模式的重原子 RMSD、每阶段原生计数、训练曲线、校正预算与克服全部时间门槛的种子数。对新机器重跑校准时重新测得的目标值依赖机器负载和执行文件构建。确认进程绑定到同一可用逻辑 CPU，无法核实宿主有无其他活动任务。

```bash
d=benchmarks/research_rebuild/cost_four
mkdir -p /tmp/fd4lrh-inputs
tar -xJf benchmarks/diverse100/holdout_round/inputs/inputs.tar.xz -C /tmp/fd4lrh-inputs
python "$d/verify.py" "$d/results" /tmp/fd4lrh-inputs/4LRH-reference.json
```

准备控制二进制索引（official、parent、stable）及候选二进制；具体 SHA256 见 `results/runs.json`，候选构建见同级 `../native/rebuild.py`。以下命令在新的输出目录开展一轮独立计时。

```bash
OPENBLAS_NUM_THREADS=1 python "$d/study.py" /tmp/fd4lrh-inputs "$bins_json" "$candidate_vina" /tmp/fd4lrh-four-new
```
