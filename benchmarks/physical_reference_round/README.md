# 同一批盲姿势用完整干态全原子力场重排

预登记的 10 个交叉受体方向均完成。有 541 个历史共同域姿势，另有生产搜索与差分进化搜索在种子 85231 各自发布的 90 个姿势。以“方向、坐标”去重后实际制备 642 个复合物。所有候选的配体重原子均与真实发布坐标逐原子核对；配体的成键、立体化学、形式电荷和初始供氢来自预先制备的 Meeko 图。排序过程只读取待评分坐标。晶体配体的坐标只用于事后算 RMSD。[事前方案](PROTOCOL.md) · [逐姿分项、哈希和氢优化调用](results/poses.csv) · [全原子坐标](results/coordinates.npz)

| 搜索来源 | 评分 | 方向平均 Top-1，Å | 中位数 | P90 / P95 | Best@3 | Oracle | Regret | >5 Å |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 历史共同池 | 原生固定零点 Vina | 2.694 | 1.684 | 6.136 / 6.575 | 2.178 | 1.456 | 1.238 | 2/10 |
| 历史共同池 | MMFF94s 真空 | 6.286 | 7.536 | 11.334 / 11.818 | 4.102 | 1.456 | 4.830 | 6/10 |
| 历史共同池 | MMFF94s 距离介电 | 6.814 | 7.536 | 11.334 / 11.818 | 4.919 | 1.456 | 5.358 | 7/10 |
| 生产搜索 | 原生发布顺序 | 4.496 | 3.791 | 8.214 / 11.768 | 3.534 | 3.246 | 1.249 | 4/10 |
| 生产搜索 | MMFF94s 真空 | 7.292 | 6.523 | 14.599 / 14.960 | 5.360 | 3.246 | 4.046 | 6/10 |
| 差分进化搜索 | 原生发布顺序 | 3.512 | 1.950 | 8.072 / 8.349 | 2.469 | 2.337 | 1.175 | 3/10 |
| 差分进化搜索 | MMFF94s 真空 | 6.280 | 5.082 | 12.148 / 12.974 | 4.509 | 2.337 | 3.942 | 5/10 |

把受体方向先按蛋白合并，每个靶点的真空力场均值都恶化：DYRK1A +0.989 Å，EPAS1 +5.807 Å，FABP4 +0.619 Å，FKBP1A +2.350 Å，RBP4 +8.195 Å。全部共同域格均非空。历史样本来自五个曾反复分析的靶点，每靶两个方向。种子 85231 的两种搜索均请求九姿，将各自完整发布池保留。后两对中替换终排分别使首姿均值恶化 2.796、2.768 Å，两者差 −0.028 Å。逐方向交互有正有负，包括 DYRK1A 3ANR→7AKL 的 +8.291 Å。这个小均值不足以推断搜索与评分在其他任务上互相独立。[逐格结果](results/cells.csv) · [完整分布统计](results/summary.csv) · [配对交互](results/interaction.csv)

## 物理模型与代码核验

完整受体使用准备包中的链、Meeko 标准残基微态与跨残基键，补齐显式 H，并核对干受体全部重原子坐标。每个配体只在孤立 MMFF94s 势上松弛 H，配体重原子与受体保持固定。两个介电臂共用氢坐标。蛋白质及配体的所有原子均参与跨分子相互作用。评分为

$$S_p=U_{L,p}^{\rm MMFF94s}+
\sum_{ij}\epsilon_{ij}\left({1.07\over x+0.07}\right)^7
\left({1.12\over x^7+0.12}-2\right)+
\sum_{ij}{332.0716\,q_iq_j\over(r_{ij}+0.05)^p},\quad x={r_{ij}\over R^*_{ij}}.$$

其中 $p=1$ 为主臂，$p=2$ 为 RDKit 原生距离介电灵敏度臂。配体内能也采用对应介电。长度单位 Å，能量单位 kcal/mol，所有跨分子电荷与 vdW 配对参数直接取自 RDKit 完整分子图。完整受体自能在同一受体与配体的姿势差中抵消。这个静态参考的自由度不含受体响应、溶剂交换、质子化平衡或热构象分布，没有温度、溶剂化学势、游离两相和标准态转换可用于推断结合自由能。[RDKit 原始实现与验证](https://pmc.ncbi.nlm.nih.gov/articles/PMC4116604/) · [MMFF94s 原始论文](https://pubmed.ncbi.nlm.nih.gov/34376030/)

预先指定的每方向第一个坐标还通过 RDKit 开启跨片段项的完整复合物路径复算。先在同一复合物图上求结合姿势能，再将配体刚性平移 3000 Å，保持完全相同的原子索引、拓扑及内部几何，用原生 1000 Å 建表距离显式排除全部跨分子对。两者差即跨分子作用。再加独立小分子全图内能，与上式校对。真实体系孔径远小于远端分离距离和建表上限。[原生整图能量](results/direct.csv) · [全量重放检查](check.py)

初轮直接用复合物能减两份单独建图自能，在 1RBP→3FMZ 差 4.61467 kcal/mol。逐项原生复算把差完整定位在成键项。RDKit 2025.09.3 的 MMFF 扭转构建在整图上调用默认有 1000 个匹配上限的子结构搜索；3FMZ 受体有 1200 个潜在中心键，视黄醇有 21 个，完整图的前 1000 个均来自受体。孤立配体扭转能 −4.6146725551，与缺失的成键差绝对值一致。两套图每个原子的 MMFF 类型、部分电荷、形式电荷及手性标签均相同。范德华及静电差分逐项复现。对这种大受体，将配体接在后面再做单次总能相减会遗漏其扭转，甚至可随配体构象改变排序。我们的候选评分从始至终分别计算小分子完整内能与所有跨分子对，逸出的扭转项只影响最初选用的验证程序。[RDKit 固定版本建场代码](https://github.com/rdkit/rdkit/blob/Release_2025_09_3/Code/GraphMol/ForceFieldHelpers/MMFF/Builder.cpp) · [前四方向](results/separate_components_first4.csv) · [首个失败的完整日志](results/separate_component_error.log) · [首个失败方向的逐项复算](results/reference_inventory.json)

## 一个能区分失败机制的例子

EPAS1 的 5TBM→4GHI 中原生选中 0.661 Å，干全原子模型选中 12.301 Å。将两者范德华项按原子对中 H 的数量拆开，含一个氢的跨分子配对分别贡献 +405.23 和 −1.82 kcal/mol，最近距离分别为 0.966 和 2.455 Å。重原子间范德华分项分别为 −1.41 和 −10.02 kcal/mol。近姿中单个受体 Ile A337 的 CG2 所连氢与配体 F（SMILES 重原子序号 24）相距 0.966 Å，单对贡献 +318.01 kcal/mol。固定配体重原子时，只松弛配体氢对这一对原子间距没有影响。Ile 甲基氢的位置来自重建模型，晶体重原子误差和这次计算都未验证其真实取向。一个重原子姿势可以非常接近晶体，但移植到接收受体、补全氢且冻结双方重原子后，对其中一个氢接触产生巨大排斥。给经验排斥加权或简单改介电并不能确定哪一侧应响应。此结果支持先让近、远姿在同一完整溶剂和受体条件下获得同等待遇，再测盆地保留与重排。当前数据不能决定放开哪一自由度一定有效。[全部赢家的接触分解](results/contacts.csv)

## 下一种物理对照如何选择

- GALigandDock 联合优化了含 Lennard–Jones、库仑、方向氢键、隐式溶剂和扭转的参数，并将多样化放置、种群遗传搜索、软硬排斥和侧链优化接在同一个模型上。85 个 Astex 同晶复合物在固定蛋白的条件下报告首姿中位 0.45 Å，另设 1,112 个非同晶复合物。它是端到端直接科学对照的优先候选。使用真实程序、公开运行设置和墙钟成本，先复算相同输入；把单篇论文的结果作为方法能力的证据，跨研究绝对数值不宜直接比较。[原论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC8218654/) · [官方执行文档](https://docs.rosettacommons.org/docs/latest/scripting_documentation/RosettaScripts/Movers/GALigandDock)
- OpenFF Sage 以量化化学和凝聚相数据优化参数。论文在相容的 AMBER 蛋白、TIP3P 水、配套配体电荷与双相计算下验证了配体自由能预测。GAFF、CHARMM/CGenFF、OPLS 同样有各自的键合、非键组合规则、1–4 缩放及配套水模型。若采用其一，使用整套官方参数，存储蛋白拓扑、配体微态/电荷及参数许可。先对同一批近/远盲姿等量松弛，比较受体侧链和显式水能否降低过度排斥且仍排除错误姿势。复制结合及溶液两腿窗间重叠和多重复收敛后才评相对亲和力。[Sage 原论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC10269353/) · [OpenMM 官方力场配置](https://docs.openmm.org/latest/userguide/application/02_running_sims.html) · [标准态与约束释放](https://doi.org/10.1021/jp0217839)
- GIST 从显式水轨迹估计局部水的能量与熵，单次 apo 图没有包含配体压入后的水重组。GCMC 可在已定水化学势下交换分子，SILCS 用显式水和不同探针的竞争分布形成相对于体相的 FragMaps。它们需要校正的体相参考和充分采样。若重排高度依赖水或封闭口袋，可在两个受体方向用独立的 apo 图作有明确代价的放置提议，计算结合结果时重新处理受体及水的响应。[GIST 原论文](https://doi.org/10.1063/1.4733951) · [GCMC 水置换和重组](https://doi.org/10.1063/1.4817344) · [SILCS 原论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2700966/)
- AMOEBA 的永久多极矩与诱导偶极子提供各向异性及随环境响应的静电。文献对胰蛋白酶与带电配体在水相和复合物两腿计算的绝对与相对结合自由能，展示了两相大项抵消的实际量级。GFN2-xTB 支持多极矩静电与密度相关色散，可审查固定局部化学图上的相对作用；QM/MM 还要验证边界截断、电荷嵌入及蛋白环境。MACE-OFF 的短程局域表示在中性闭壳层有机分子上训练和验证，用它改善构象/扭转表面前应检测分子是否在适用域内。这些各有明确用途，均需要独立处理溶剂、受体和盆地取样。[AMOEBA 原论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2359813/) · [GFN2-xTB 原论文](https://doi.org/10.1021/acs.jctc.8b01176) · [MACE-OFF 原论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC12123624/)

## 复现

从仓库根目录运行。当前数据由 RDKit 2025.09.3、Meeko 0.7.1、NumPy 与 SciPy 产生。固定 Python 哈希种子确保 Meeko 对残基集合的拼接顺序可重复。第一条检查只需 NumPy 与 SciPy。所有池、接收受体、配体图及配准源都在此分支归档。

```bash
python benchmarks/physical_reference_round/check.py
d=$(mktemp -d)
mkdir "$d/pools"
tar xf benchmarks/search_reconstruction_round/fixed/raw.tar.xz -C "$d/pools"
export PYTHONHASHSEED=0 OPENBLAS_NUM_THREADS=1
p=benchmarks/physical_reference_round
python "$p/evaluate.py" "$d/pools" "$d/work" "$d/analysis"
python "$p/summarize.py" "$d/analysis"
python "$p/evaluate.py" "$d/pools" "$d/direct" "$d/analysis" --direct
python "$p/contacts.py" "$d/pools" "$d/contacts" "$d/analysis"
python "$p/reference_inventory.py" "$d/pools" "$d/inventory" "$d/analysis/reference_inventory.json"
cmp "$d/analysis/poses.csv" "$p/results/poses.csv"
```

主实验去重后的 642 个姿势使用 59,886 次配体氢优化能量调用和同数梯度调用，另有每姿两份纯配体内能和两臂共享的一份跨分子距离/相互作用求和。主数据从输入恢复到全量结果序列化使用 CPU 26.88 秒、墙钟 28.19 秒、峰值 247,724 KiB。另一进程从已归档的新搜索池重跑得到逐字节相同的 721 行分数记录和逐数组相同的坐标。原生整图两条路径逐个完整复核 10 个方向共使用 613.38 CPU 秒、615.05 墙钟秒、峰值 1,495,984 KiB，20 个分项检查的最大偏差为 2.58×10⁻¹⁰ kcal/mol。干净检出生成的 652 个坐标数组完全一致。[干净重放与接触诊断开销](results/clean_repeat.json)这些成本均在保留真实引擎原始搜索成本的基础上另计。[主实验开销及输入哈希](results/receipt.json) · [完整原生核验开销](results/direct_receipt.json)
