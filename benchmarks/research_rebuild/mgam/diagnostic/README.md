# MGAM 的近姿能否生成、局优保留并在同一势上胜出？

这是已揭盲追加诊断。四个方向的 40 个发布池共 335 个模式，按每个方向的有序全原子坐标去重后有 263 个盲姿。两类知情起点提供了不同的答案。直接采用实验内部几何进行局优，4 个近实验终点中有 3 个能击败该方向所有盲姿。严格采用原盲对接配体的内部几何后，仍可在 4 个方向构造近姿且在原生局优后保留，但这些终点 **0/4** 在同一固定势上击败全部盲姿。[起始方案](PROTOCOL.md) · [原运动域追加登记](MANIFOLD.md)

## 共同评分与两类知情起点

从 40 个原生 PDBQT 中逐 MODEL 读取坐标。逐项核对原配体原子顺序、序号、类型、部分电荷、刚性分片、BRANCH 连接及 TORSDOF，保留每个模式的来源、种子和原排名。从 Meeko 的映射和 RDKit 立体 SMILES 构造化学边，加入所有显式极性氢与其父原子的边。分别用稳定源码解析准备构象、显式成键的准备构象及显式成键的参考构象，核对原子序号到 XS/AD 类型、部分电荷、可旋键、所有共价边及分子内相互作用对和类型表索引。四方向的三套原生签名逐字节相等。[拓扑回执](results/topology.csv)

对所有坐标在原始准备配体图上调用稳定 Vina 显式受体的 `set_pose_coordinates_for_scoring` 与 `score(0.0)`。每个配体采用相同的未结合能量零点 U=0 kcal/mol；表内比较限于同一方向。另记录每个坐标的自身分子内参考分、inter、intra。这个共同零点便于比较跨来源池的相同分子，不代表溶液相自由能。固定评分重排改变原生首位 **0/40**。[候选的逐模式来源](results/members.csv) · [271 个坐标的第一组全精度分解](results/scores.csv)

第一类起点把沉积配体的重原子坐标按既有对称映射放入接收体坐标系，交叉任务复用已冻结的受体对齐；未观测的极性氢从准确映射的共价父原子传递准备态键向量。用真实稳定二进制加 `--ligand_bonds` 从此起点运行 `--local_only`。这保留实验形状中的键长、键角及环构象，区别于历史盲输入。

第二类起点从原始 PDBQT 准备态及其中全部氢出发。按 BRANCH 实际次序对完整子树绕父–子原子键旋转，随后的刚体平移与正旋转由给定扭角下的最优重原子受体帧拟合决定。零角加 15 个固定 Sobol 条件的 L-BFGS-B 拟合，使用 Kabsch 消去刚体参数和扭转解析梯度，并逐方向作有限差分核验。四方向均进行了 16 次，完整记录终止状态、目标值和角度。选择实测最低的 RMSD，得到可实现几何误差的**上界**。独立将每个不重叠刚性重原子片段分开最佳拟合，得较松的下界，DSK 为 0.199 Å，MIG 为 0.248 Å。准备态与实验态的单条重原子键长差最大约为 0.035、0.024 Å。不能仅由键长差确定是哪种内坐标贡献了能量差。[所有拟合与参数](results/manifold/fits.csv) · [片段下界](results/fragments.csv)

| 查询 → 受体 | 盲池不同坐标 / Oracle Å | 原参考插入名次 | 实验内部几何局优 RMSD / 名次 | 原盲运动域可达上界 Å | 原盲运动域局优 RMSD / 名次 | 后者比分最低盲姿高 kcal/mol |
|---|---:|---:|---:|---:|---:|---:|
| DSK 3L4U → 3L4U | 68 / 6.067 | 4 | 0.377 / 1 | 0.730 | 1.053 / 21 | +1.293 |
| DSK 3L4U → 3L4W | 60 / 5.841 | 12 | 0.422 / 1 | 0.730 | 1.253 / 19 | +1.596 |
| MIG 3L4W → 3L4U | 67 / 3.523 | 63 | 0.858 / 11 | 0.630 | 1.220 / 17 | +2.014 |
| MIG 3L4W → 3L4W | 68 / 4.188 | 1 | 0.304 / 1 | 0.630 | 1.096 / 3 | +0.147 |

插入名次为「比这一知情姿势固定分更低的不同盲姿数 + 1」。每个知情点分别与同一盲池比较，不将多个知情点相互排名。实验内部几何局优的固定能相对盲最低分别为 −0.815、−0.511、+1.519、−1.290 kcal/mol。在 40 个单独发布池中，这四个知情终点对应地可排第一 34 次，原始未松弛参考可排第一 21 次。若改用原盲运动域，四个未松弛几何拟合的插入名次为 64、45、63、49。局优显著提高评分，仍留下上表所示的错误赢家。两种路径显示所报势能对准备构象中冻结几何的依赖；不能由这些知情终点推断所有近姿的最优能或从随机起点进入其盆地的概率。[40 池逐池对照](results/pools.csv) · [第一组四方向汇总](results/directions.csv) · [原盲运动域四方向汇总](results/manifold/directions.csv)

## 原始证据与复算

保存了所有评分输入、完整精度的原图势输出、真实稳定 CLI 日志及调用参数；第一组 271 个坐标全部可评。12 个代表坐标用发布 CLI 的 `--pose_coordinates --unbound_energy 0` 复核，最大差 0.000470 kcal/mol，符合 CLI 仅输出小数点后三位的精度。第一组 4 个批评分进程合计 0.457 CPU 秒及 1.024 墙钟秒，4 个局优进程合计 2.079／4.558 秒，另 12 个 CLI 交叉计算合计 1.114／2.542 秒；单次峰值不超过 47,656 KiB。局部优化发布程序没有返回内部 E/G 计数。原盲运动域的每份拟合另存全原子坐标、刚体矩阵及扭角、所有片段内及共价距离核验、CPU/墙钟和八份额外 CLI 对照。以另一份 Rodrigues 逐键公式从原始数据重建全部四个拟合的重原子和氢，最大全原子坐标分量差 0.000500 Å；8 个固定分从 CLI 重算最大差 0.000455 kcal/mol。控制仅说明坐标精度内的评分、原运动域可达性和特定局优输出。[第一组复核](results/verification.json) · [运动域复核](results/manifold/verification.json) · [第一组原始包](results/raw.tar.xz) · [运动域原始包](results/manifold/raw.tar.xz)

重新解包父归档并完全重复两组原生实验，逐姿势能、40 池来源、CLI 分数、原生拓扑、64 次拟合和四方向最终结果六份文件逐字节相同。[独立完全重跑回执](results/independent_native_repeat.json)

在仓库根目录执行。原始输出的重放不需要编译器或 RDKit。重新运行拟合需要 NumPy、SciPy、RDKit；`stable_objs` 指向 [控制重建](../../source_controls/) 的 `stable/obj`；`stable_vina` 是该控制研究核验的历史发布 ELF（7e4628db…）；`boost_prefix` 是其构建所用源码兼容的 Boost 1.83 安装前缀。

```bash
diag=benchmarks/research_rebuild/mgam/diagnostic
base=benchmarks/research_rebuild/mgam
work_dir=$(mktemp -d)
python "$diag/replay.py" "$base/raw.tar.xz" "$diag/results"
python "$diag/check_manifold.py" "$base/raw.tar.xz" "$diag/results" "$diag/results/manifold"
tar -xJf "$base/raw.tar.xz" -C "$work_dir"
bash "$diag/build.sh" . "$stable_objs" "$boost_prefix" "$work_dir/probes"
OPENBLAS_NUM_THREADS=1 python "$diag/study.py" --experiment "$work_dir" --out "$work_dir/diag" --probes "$work_dir/probes" --stable "$stable_vina"
OPENBLAS_NUM_THREADS=1 python "$diag/manifold.py" --experiment "$work_dir" --diag "$work_dir/diag" --out "$work_dir/manifold" --probes "$work_dir/probes" --stable "$stable_vina"
cmp "$work_dir/diag/scores.csv" "$diag/results/scores.csv"
cmp "$work_dir/manifold/directions.csv" "$diag/results/manifold/directions.csv"
```
