# MGAM 原始化学图、蛋白参考系与整池离线复核

从 MGAM 存档中两个沉积 PDB、两个 CCD、两个输入 PDBQT 出发，独立重建化学图映射及受体坐标变换。40 个计划中的池全部存在，335 个输出模式的连续 RMSD 与公布值最大差为 1.43×10⁻¹⁴ Å。直接逐对计算的最近受体重原子距离逐模式吻合。五臂各有全集、同源、交叉三种分层汇总，全部 15 行统计量与原表一致。验证覆盖输入、二进制与日志哈希、模式分数、各池的 Top1、Best@3/5、Oracle、Regret、严重错姿、命中、成本及五个分位数。

**化学映射。** 独立程序以 CCD 的原子、键序与形式电荷重建重原子图，直接读取沉积晶体坐标赋予立体构型，将晶体图反向匹配到输入 PDBQT 中的带立体 SMILES，通过 SMILES IDX 转到每个输出序列号。DSK 有 22 个重原子、形式电荷 +1，MIG 有 14 个重原子、形式电荷 0。两者各有一个完整保立体匹配。对每种分子的全部 CCD 手性中心，在每个输出核对固定邻居次序的有向体积，2,160 次符号均与沉积结构一致。

**硫中心的标记差异。** DSK 的 SAV 在 CCD 原子字段及 RDKit 旧优先序算法中标为 S，同一实验坐标用 RDKit 的准确 CIP 实现得到 R，准备后 SMILES 图也得到 R。将硫邻居固定为 CAL、CAM、CAU，晶体、CCD 理想构象、输入构象的标量三重积依次为 +5.411、+5.737、+5.777 Å³，给出了相同局部手性的独立几何证据。其余 8 个 DSK 及 4 个 MIG 的 CCD 中心与准确 CIP 一致。制备中的 UFFTYPER 电荷警告可在原始 preparation.log 和离线再生中观察到。映射与坐标复核不能验证电荷模型的物理适用性。

**跨受体。** 对本对具有相同局部残基编号的结构，直接用各自原始链 A 和离各自配体质心 14 Å 内的共同同名残基选择 Cα，无需读取原保存的配对列表。Horn 四元数解与原 SVD 所得刚体变换相符。两个方向的 Cα 配对均为 50 对，残差 0.192265 Å，旋转行列式 +1，投影配体质心距另一个配体质心 3.490093 Å。将每个晶体参考按该变换投到接收体，对接姿势直接在此坐标系计算误差。

**离线可复算范围。** 在禁用 Python 网络连接和 DNS 的新进程中解包原始 139 个文件；原版评分程序生成的 cells.csv、ranks.csv、summary.csv 与归档逐字节相同。另建只含 5 个原始缓存文件的空制备目录，在同一仓库中重跑制备。5 个缓存与 12 个派生输入的哈希全部一致，含历史参照的 freeze.json 完整重现。两个验证器均不需要调用对接二进制。重做制备需预先安装依赖及使用仓库自带的历史隔离档案。单独复制 raw.tar.xz 无法替代这些依赖。重跑原生搜索另需三个对照 ELF 以及指定构建的候选，相关身份与构建步骤在同级 native/ 目录。本复核没有重测搜索 CPU 时间。

从仓库根目录执行。快速独立复核需 NumPy、SciPy、Gemmi、RDKit；完整原生制备与表格重放另需 pandas、Meeko。已实际运行的 Python 及依赖版本在 offline.json 中。

```bash
base=benchmarks/research_rebuild
OPENBLAS_NUM_THREADS=1 python "$base/mgam_independent/replay.py" "$base/mgam" > /tmp/mgam-verified.json
diff "$base/mgam_independent/verified.json" /tmp/mgam-verified.json
OPENBLAS_NUM_THREADS=1 python "$base/mgam_independent/offline.py" "$base/mgam" > /tmp/mgam-offline.json
diff "$base/mgam_independent/offline.json" /tmp/mgam-offline.json
```
