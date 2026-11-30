# 4LRH 的独立实耗配平

训练种子 671003 在 6,000 和 48,000 两档预算的两次交错重复，给出了共同目标 **0.5046602 个整进程 CPU 秒**。根据训练记录线性插值得到每条轨迹的上限，生产 Pro 为 20,747，Halton 为 24,001。训练仅用耗时确定预算。对两个未参与校准的种子，在此固定预算下各做三轮交错确认。全部运行固定在逻辑核 8，同一时刻只启动一个测试进程。宿主的独占使用权未经确认。

| 独立确认种子 | 三次 Halton / 生产 CPU 比 | 生产 Top1 / Oracle（Å） | Halton Top1 / Oracle（Å） | 配对 Top1 差（Å） |
|---|---|---|---|---:|
| 671029 | 1.0268 / 1.0315 / 1.0393 | 13.3735 / 7.3025 | 10.4626 / 10.4626 | −2.9109 |
| 671051 | 1.0085 / 1.0083 / 1.0196 | 6.3115 / 4.7973 | 15.7209 / 13.5657 | +9.4094 |

严格配平通过 **2/2** 种子。12 次确认的单次 CPU/目标比为 0.9721–1.0519，各臂/种子的最大与最小 CPU 比为 1.0058–1.0583。四组的三个同种子坐标池均逐字节一致。Halton 的两种子平均 Top1 RMSD 增加 **3.2493 Å**，两种子的 Oracle 均变差。两臂的首姿均有 2/2 超过 5 Å，生产各输出 9 个模式，Halton 各输出 4 个。种子重复只提供一个已揭盲靶点/配体的条件比较。天然盒子的几何已知；不能从此推出新家族泛化能力。实际成本证据只覆盖本表中的两只具体 ELF。

6 次生产确认累计 2.9949 CPU 秒、2.9968 墙钟秒，hunt / second / explicit 的 evals 为 361,194 / 12,681 / 1,173。6 次 Halton 确认累计 3.0615 CPU 秒、3.0632 墙钟秒，evals 为 218,454 / 213,732 / 1,563。两者观察到的每进程最高 RSS 均为 26,032 KiB。包含 8 次训练在内，20 个整进程总耗 10.5277 CPU 秒、10.5543 墙钟秒。每个局部优化器的实际目标评估和调用按原生搜索计数器的定义收集；额外的能量单点与梯度分离计数未观测。两个 ELF 含不同的构建条件。此实验没有为官方 Vina 和原始 FastDock 建立同时合格的四方实耗区间。

原始日志与所有输出模式在 `results/raw.tar.xz`。完整原始计时、命令、哈希、各阶段计数和每个模式的对称 RMSD 在 `results/runs.json`。预算、门槛、Best@3/5、Oracle 和 Regret 在 `results/calibration.json` 和 `results/confirmation.json`。独立脚本从全部 20 个 PDBQT、准备好的化学对称映射和 wait4 收据复核坐标分布与成本判据。重独立计时时新的目标随机器变化，原始收据可作完全确定的复算。

从仓库根目录提取同一准备归档并核验：

```bash
d=benchmarks/research_rebuild/cost
mkdir -p /tmp/fd4lrh-inputs
tar -xJf benchmarks/diverse100/holdout_round/inputs/inputs.tar.xz -C /tmp/fd4lrh-inputs
python "$d/verify.py" "$d/results" /tmp/fd4lrh-inputs/4LRH-reference.json
```

重新执行校准时，使用 `../native/build.json` 和 `../native/rebuild.py` 中固定的二进制，令 prod、halton 指向两者的路径，再执行以下命令。每次新运行使用独立的输出目录。

```bash
OPENBLAS_NUM_THREADS=1 python "$d/run.py" /tmp/fd4lrh-inputs "$prod" "$halton" /tmp/fd4lrh-new
```
