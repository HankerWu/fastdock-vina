# 用受体极性位点对生成盲起点，再用原生势局优

在已揭盲的 MGAM 上，比较了两种不读取实验配体坐标的生成器。两臂从相同的盲输入内部几何出发；一臂让配体的一对供/受体特征与蛋白互补的两个投影位点对齐，再采样绕轴旋转。另一臂在原盒内均匀采样中心，以 Haar 测度采样方向。每个方向、种子和臂都实际生成 512 个全重原子在盒内的刚体姿势，使用冻结的同一粗分与同一多样性判据筛八，随后按原配体化学图局优，再用 U=0 的完整稳定 Vina 分数对八个终点排序。代码与筛选公式的事前方案见 [PROTOCOL.md](PROTOCOL.md)，该方案已在 [7bdd224](https://github.com/HankerWu/fastdock-vina/commit/7bdd2249e384622d22e6265016905afb25d399f9) 发布。

| 八个方向/种子格，各臂 4096 次生成 | 极性对锚定 | 均匀刚体 |
|---|---:|---:|
| 生成 512 姿势的池最佳，Å | 2.726 | 3.646 |
| 含 ≤2 Å 姿势的生成池 | 3/8 | 0/8 |
| 筛到八姿后的池最佳，Å | 6.797 | 9.016 |
| 局优、共同精排后 Top-1，Å | 8.377 | 8.493 |
| 终点池最佳 / Regret，Å | 6.454 / 1.923 | 7.656 / 0.837 |
| 首姿 >5 Å | 7/8 | 8/8 |
| 生成 / 64 次局优 / 固定精排，进程 CPU 秒 | 16.872 / 29.624 / 0.789 | 4.148 / 30.873 / 0.949 |

生成域的 Oracle 在八个配对上均有改善；精排首姿为四优四劣。三个近姿都来自 miglitol，跨向 3L4U 的两枚种子为 1.668 与 1.979 Å，同源 3L4W 的第二枚种子为 1.738 Å。在各自 512 项初始粗分的名次分别是 84、36、80，筛八时全部丢失。DSK 两个方向都没有生成 ≤2 Å 姿势。两臂均有 64/64 个原生局优成功，没有一个终点达到 2 Å。可继续检验有方向的有条件生成，当前粗筛和终排组合没有晋级依据。每次几何生成、八个局优和固定评分均计量；局优原生日志没有逐步 E/G 计数。固定探针每端点实际调用 score(0) 和原自参考 score()，最终排序只用前者。训练开发暴露、单个家族和单一微态均限制外推。[逐姿几何](results/proposals.csv.gz) · [每个终点及原始成本](results/endpoints.csv) · [配对变化](results/paired.csv)

## 从原始输入重建

使用 Python、NumPy、SciPy、RDKit、Gemmi。前两条命令恢复保留完整性索引的原始作业和封存时钟，并在原始 PDB/CCD 上独立复算全量数据。要重新生成与运行，后续三步使用两臂共同配体、受体和盒。stable 为与 1c672a8 源树相符的已认证 ELF；probes 包含同源 score 与 topology，构建见同级的 [诊断](../diagnostic/README.md)。首次生成和原生局优不用实验配体坐标。独立评测在确认 16 个原生池写齐后才读取实验几何。

```bash
d=benchmarks/research_rebuild/mgam
python "$d/anchor/archive.py" unpack /tmp/fd-anchor-raw
OPENBLAS_NUM_THREADS=1 python "$d/anchor/evaluate.py" /tmp/fd-anchor-raw /tmp/fd-anchor-results
diff -rq "$d/anchor/results" /tmp/fd-anchor-results

python "$d/seal.py" unpack /tmp/fd-mgam-input
OPENBLAS_NUM_THREADS=1 python "$d/anchor/generate.py" /tmp/fd-mgam-input /tmp/fd-new-starts
python "$d/anchor/native.py" /tmp/fd-mgam-input /tmp/fd-new-starts "$stable" "$probes"
OPENBLAS_NUM_THREADS=1 python "$d/anchor/evaluate.py" /tmp/fd-new-starts /tmp/fd-new-results
```

新运行的时钟与路径单列；归档包含原轮次各阶段的 CPU、墙钟、最高原生 RSS、每次保留的 PDBQT、全部 8192 个刚体变换及完整局优/精排日志。[原始归档](raw.tar.xz) · [完整性清单](inventory.json)

在远端提交 b1f517f 的干净检出上，以 3L4W→3L4U、410017 为冻结样本独立执行两个生成器和全部 16 个原生局优。1,024 个变换、粗分、16 份筛选起点、16 份终点坐标和固定分均重现，最大坐标误差与分差均为零。第 202 号锚定提议的 1.667774 Å 与粗排第 84 位均重现。[独立原生重放收据](native_replay.json)
