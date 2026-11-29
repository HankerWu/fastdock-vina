# 用局优前的已接受构象继续全局搜索

研究候选 66e616972d30057f82f773d4ccdb98c4b088a784，父提交 1c672a8，src 树 651fa120e1a7a406210df832d7f5c6817c3fe15e。普通 CLI 继续使用部署版已接受态恢复、正曲率保护及实际的第十试网格步长。唯一变更文件是 monte_carlo.cpp。固定五靶交叉面板上，发布池 Oracle 比部署版低 1.598 Å，也比两份上游各低 0.121 Å。首姿比部署版低 2.217 Å，但仍比上游各高 0.325 Å。在旧种子的九靶回归中，池覆盖优势和排序损失都扩大。另用八枚新种子时，候选相对部署的首姿收益仍为 0.841 Å，而相对上游的池 Oracle 改为落后 0.584 Å。本候选留作研究对照。[事前设计](PROTOCOL.md) · [补充轨迹协议](TRACE_PLAN.md) · [源码差分](preimage.patch) · [真实提交增量 bundle](candidate.bundle) · [洁净重编身份](rebuild.json)

## 三条实际可执行的链

1. 部署版 A 把一次新提议的网格 hunt 局优返回作为候选。触发 save 时，第二次不同软化强度的局优可覆写下一次扰动的源坐标和参考能量。
2. 原部署二进制的 `--separate_hunt_chain` 选项构成对照 B。下一次从接受的 hunt 返回坐标出发，以该返回的 hunt 能量为参考。第二局优只写保存副本。旋转扰动按实际被扰动构象计算回转半径。
3. 候选 C 在 B 的相同 hunt 能量、save 条件和归档方式下，记住每次被接受提议的**局优前**坐标，下一步从该坐标扰动。输出交给 save 的仍是实际 hunt 返回。拒绝后继续从上次接受的输入出发。候选的可选 `--separate_hunt_chain` 保留 B 的步进语义，供源级阴性对照。A→B 同时改变参考能量、保存反馈和旋转半径来源。B→C 的干预仅改变后续扰动源，并允许其全部下游结果自由演化。

该机制借用 Wales 和 Doye 的变换势面概念，令提议坐标 x 对应的搜索目标取有限次局优 Q(x) 后的 hunt 分数。原论文研究 Lennard-Jones 团簇。其结论不提供该算法在对接中的优势保证。有限 Q 不必达到驻点，且提议步幅依赖构象；轨迹访问频率不用于估计平衡结合概率或自由能。原文可见 [Wales & Doye 1997](https://doi.org/10.1021/jp970984n)，以及专门比较两种步进方式的 [White & Mayne 1998](https://doi.org/10.1016/S0009-2614(98)00431-X)。

## 固定预算、默认与历史成本分配

| 固定终点，均值 Å | 官方 | 父版 | 部署 A | 候选 C |
|---|---:|---:|---:|---:|
| 交叉 Top-1（20） | 2.863 | 2.863 | 5.405 | 3.187 |
| 交叉 Best@5 | 2.502 | 2.502 | 4.315 | 2.472 |
| 交叉 Oracle | 2.482 | 2.482 | 3.959 | 2.361 |
| 交叉 Regret | 0.380 | 0.380 | 1.446 | 0.826 |
| 同晶 Top-1（20） | 6.794 | 6.794 | 6.792 | 5.914 |
| 默认 Top-1（5） | 2.372 | 2.372 | 2.701 | 2.576 |
| 历史配额交叉 Top-1（20） | 4.709 | 2.536 | 3.890 | 2.532 |

交叉 C 第一、二、三四分位数为 0.928、2.457、5.523 Å，P90/P95 为 7.248/7.627 Å。官方和父版 P95 各为 5.867，部署为 13.811。超过 5 Å 的格数为 5、5、11、5，四臂没有空池。相对部署 12 改善、8 恶化，相对官方或父版各 11 改善、9 恶化。按完整靶点重采五组的经验 95% 区间，C 减部署为 [−4.960, −0.134] Å，C 减任一上游为 [−0.457,+1.001] Å。这是已知五靶数据的敏感性分析；留下/去掉某靶点也不能模拟真正独立家族。旧配额包含按不同引擎分配的预算和已知历史测时，与本机时间匹配另作评价。五例原生默认需要明显多于 12k 的计算量。[260 格完整分布](comparison/cells.csv) · [逐目标、分位数、Best@5、Oracle、Regret](comparison/summary.csv) · [逐格配对](comparison/paired.csv) · [配对均值及变动量](comparison/paired_summary.csv) · [靶点重采样](comparison/target_uncertainty.csv)

## 控制实验和真实中间态

交叉面板 A→B 的 Top-1 和 Oracle 分别恶化 0.561 和 0.685 Å。B→C 的 Top-1、Oracle 和 Regret 平均分别下降 2.778、2.284 和 0.495 Å。五靶的 B→C 平均 Oracle 均下降；FKBP1A 的 Oracle 下降 0.114 Å，Regret 上升 0.577 Å，使该靶首姿恶化 0.463 Å。同晶 B→C 的 Top-1 下降 1.500 Å，Oracle 下降 1.946 Å，Regret 上升 0.447 Å。[逐格因子对照](comparison/factor_pairs.csv) · [按靶汇总](comparison/factor.csv)

| 每格的最佳 RMSD 均值，Å | B | C | B 中 ≤2 Å 的格数 | C 中 ≤2 Å 的格数 |
|---|---:|---:|---:|---:|
| 访问过的 hunt 返回 | 3.123 | 1.737 | 8/20 | 12/20 |
| 接受过的 hunt 返回 | 3.922 | 2.085 | 8/20 | 10/20 |
| 第二局优返回 | 4.251 | 2.303 | 6/20 | 8/20 |
| 实际发布池 | 4.645 | 2.361 | 5/20 | 8/20 |
| 实际首姿 | 5.966 | 3.187 | 1/20 | 8/20 |

观测器 B 的全部 20 格发布坐标和三阶段 E/G 与原部署加 B 选项完全相同；观测器 C 的 20 格发布坐标和计数与无观测器的 C 完全相同。B 和 C 的 60 对 worker 仅在第零步核对同一未局优提议、hunt 返回和 save 返回。B、C 分别执行 19,220、12,337 次 hunt，接受 12,822、3,738 次，进入第二局优 3,789、1,394 次。全部 hunt 中 ≤2 Å 的访问次数从 320 降至 182，但覆盖的运行格由 8 增至 12。因子 C 在较少提议、较少 save 下找到了更多格的近参考状态；每个格或 worker 内的多次访问是相关事件。各阶段可能主动改变坐标，表格相邻行不能按集合包含关系解读。[逐格中间态](trajectories/stages.csv) · [原始坐标、CLI 收据和计数](trajectories/) · [独立统计及阴性控制](trajectories.py)

## 已揭盲九靶回归

固定五靶结果揭盲后，再补齐原九靶纵向回归中的另外四个靶点。ESR1、BRD4、MAPK14、HSP90AA1 各取原两受体的全部可用同晶与双向交叉格；沿用 BRD4 历史制备失败的一例。新的 32 次候选运行发布 286 个结构，转移参考和重原子对称映射另行复算。每靶等权四格，九靶交叉合计 36 格。官方、父版、部署、候选的 Top-1 为 3.961、3.961、5.739、4.285 Å，Oracle 为 3.027、3.027、4.259、2.543 Å，Regret 为 0.934、0.934、1.480、1.741 Å，P95 为 7.158、7.158、15.264、8.871 Å。候选挽回 ESR1 的交叉首姿（9.260→3.827 Å），在 BRD4（6.155→7.659）、MAPK14（4.508→5.397）和 HSP90AA1（4.704→5.741）仍有退化。ESR1 的 Oracle 为 0.817 Å，Regret 达 3.010 Å。就九靶而言，C 相对上游的池 Oracle 优势约 0.484 Å，被额外约 0.807 Å 的池内排序损失抵消。不同提议源改变了排入池中的竞争构象；这条等式分解发布结果，不能确定应补哪一项物理作用。九靶均为已知回归数据。[追加范围](DISCLOSED.md) · [九靶完整分布](disclosed/pooled/summary.csv) · [逐格](disclosed/pooled/paired.csv)

## 八枚新种子的四份真实源码复现

沿用五靶十个固定交叉方向、此前锁定的八枚新种子和同一 12k 预算。320/320 个 CLI 完成，共 2,854 个发布构象由另一坐标解析与配准实现复核，最大差 8.89×10⁻¹⁵ Å。所有结论按每枚种子的十方向配对，再检查逐靶均值。这里测试随机路径敏感性，所有受体和骨架均为已知回归样本。

| 新种子交叉，每臂 80 格 | 官方 | 父版 | 部署 A | 候选 C |
|---|---:|---:|---:|---:|
| Top-1 均值 / 中位数 Å | 4.130 / 2.862 | 4.130 / 2.862 | 6.286 / 5.548 | 5.445 / 4.813 |
| Best@5 / Oracle Å | 3.521 / 3.357 | 3.521 / 3.357 | 5.398 / 5.167 | 4.220 / 3.941 |
| Regret Å | 0.773 | 0.773 | 1.119 | 1.504 |
| P90 / P95 Å | 8.214 / 10.627 | 8.214 / 10.627 | 14.053 / 14.632 | 12.717 / 13.971 |
| 首姿 >5 Å / 空池 | 33 / 0 | 33 / 0 | 44 / 0 | 39 / 0 |

候选相对部署的平均改善由 2.217 缩至 0.841 Å；8 枚种子中 7 枚改善，各枚差值从 −2.186 至 +1.270 Å。逐次去掉一个靶点，五个剩余平均差均为负（−1.388 至 −0.228）。相对两份上游候选各高 1.315 Å，7/8 枚种子退化，去掉任一靶仍落后 1.038–1.609 Å。每个种子的比较均包含原十个方向。旧两枚种子上 C 的 Oracle 比上游各低 0.121 Å；新八枚上反而高 0.584 Å，额外排序损失另有 0.731 Å。研究路线必须同时处理漏掉可用构象和高分错误构象。四源运行合计 174.970 CPU 秒、184.793 逐作业墙钟秒、峰值 558,404 KiB。经本轮重建的官方、父版、部署、候选都走正常入口；原版缺原生阶段计数。[冻结范围](SEEDS.md) · [四源码逐格结果](seeds/comparison/cells.csv) · [逐种子效果](seeds/comparison/by_seed.csv) · [逐靶分位数与尾部](seeds/comparison/summary.csv) · [靶点和种子敏感性](seeds/comparison/sensitivity.csv)

## 身份、成本和复现

新生产候选已在独立检出复编，ELF SHA-256 为 786c4a41cd2a89c04500dc1d4116bac98720ee6fd5260b6053974379e8850e8f。机制消融使用可复现的部署二进制和显式命令行。候选 65 格共 575 个模式，耗 188.516 CPU 秒、189.799 逐任务墙钟秒、峰值 63,072 KiB；hunt、save、显式精修 E/G 分别为 49,610,685、182,140、16,149。B 消融 40 格为 9.968 CPU 秒、10.522 逐任务墙钟秒、63,140 KiB。40 次带观测的交叉运行另计 10.554 CPU 秒、11.079 逐任务墙钟秒、63,656 KiB。九靶补算 32 例再用 7.911 CPU 秒、8.319 逐任务墙钟秒、59,672 KiB。固定输入归档在 four_versions/inputs.json 登记，复用历史制备；交叉组既有制备时间 22.817 CPU 秒，同晶组早期制备成本缺失。实际命令和资源覆盖读入至最终排名和写出，分阶段 E/G 可测，此表没有各阶段分开的 CPU 计时。不同日期的历史 CPU 读数不能推导等成本精度。[首次构建](build.log) · [独立编译与默认选项哈希](rebuild.json) · [真实结构成本](preimage/cells.csv) · [同机成本验证](../rebaseline_validation/)

从仓库根运行。复算九靶需 RDKit，其他结构统计需 NumPy 2.3.5 和 SciPy。BOOST 指向与系统动态库匹配的 1.83 头和库。若要逐字节重现历史 ELF，请在 /tmp/fastdock-ache-tools/boost 提供这个 prefix。BINS 中的 official、parent、stable 来自 gate_cost/build.py 的源和身份检验。

```bash
export OPENBLAS_NUM_THREADS=1
D=benchmarks/rebaseline_search
python "$D/analysis.py"
python "$D/trajectories.py" analyze "$D/trajectories"
python "$D/disclosed.py" summarize
python "$D/seeds.py" analyze
python "$D/rebuild.py" "$WORK/clean" "$BOOST" --jobs 2
C="$WORK/clean/build/vina"
python "$D/fixed.py" preimage "$C" "$WORK/walk" "$WORK/walk-results" --jobs 3
python "$D/fixed.py" quenched "$BINS/stable/vina" "$WORK/control" "$WORK/control-results" --jobs 2
python "$D/seeds.py" run "$BINS" "$C" "$WORK/additional" "$WORK/additional-results" --jobs 4
for t in ESR1 BRD4 MAPK14 HSP90AA1; do
  python "$D/disclosed.py" run "$t" "$C" "$WORK/regression-$t" "$WORK/regression-results/$t"
done
```

如需重制观测器，从同一 bundle 检出完整候选（包含 source/.git），编译选项及全部对象必须与该候选对应。单独编换无预测输入的 monte_carlo.cpp，真实对接命令和原始 PDBQT 对照仍逐格验证。

```bash
git -C "$WORK/clean/source" checkout --detach FETCH_HEAD
python "$D/observe.py" "$WORK/clean/source" "$WORK/clean/build" "$WORK/observer" "$BOOST"
python "$D/trajectories.py" run "$WORK/observer/vina" "$WORK/trace-work" "$WORK/trace-results" --jobs 2
```
