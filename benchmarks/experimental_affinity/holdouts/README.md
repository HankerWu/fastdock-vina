# Frozen A–E affinity holdouts

This readout joins the immutable master assay identities and [split memberships](../split_membership.csv) to the [four-source process receipts](../native/results/processes.csv.gz) and [FOLR2 transfer attempts](../native/folr2_transfer/results/processes.csv). It uses successful first-mode scores, preserving the two-seed archive median, one-seed nominal reuse and one-seed native defaults as separate cohorts. All source file hashes, including both protocols and the split checksum manifest, are in [inputs.sha256](inputs.sha256). These assays were publicly disclosed and their prior research exposure is recorded in the master. No new docking jobs were required.

All 62 registered fold-by-assay cells have a [coverage record](results/coverage.csv). Nineteen cells have test records and compatible predictions. Expanding those cells by receptor, budget, execution cohort and source produces 156 strata, 344 held-out ligand predictions and 356 within-test pair records. These counts reuse compounds, assays and sometimes exact pose files across different diagnostic readouts. They cannot be treated as independent samples.

| Frozen evaluation | Method strata | Train-only fits | Defined test Spearman | Qualification |
|---|---:|---:|---:|---|
| A, grouped random | 40 | 36 | 8 | The BACE1 test pair is shared across source/receptor readouts. Direct FOLR assay cells generally have a single test molecule. |
| B, chemical components | 76 | 44 | 32 | Components use the frozen joint Murcko and fingerprint-neighbor graph. An assay receiving one test ligand has no pair ranking. |
| C, series | 0 | 0 | 0 | Every included target currently has one literature series. |
| D, target | 40 | 0 | 36 | Score held targets with the fixed docking engines. Forbid cross-target label calibration. FOLR1/FOLR2 share a receptor family and paper. |
| E, external family | 0 | 0 | 0 | The remaining candidate families are disclosed and have no qualifying unseen-family test. |

The T4L L99A experimental pilot has assigned A and D test records. Four-source docking predictions for its five ligands are absent, so both cells are explicitly unscored. Its single B component and C series remain indivisible. The FOLR competitive cell, published concentration limits, single determination and ND rows keep their frozen exclusions. The eight-compound historical BACE1 extension has no new master split and contributes no test record here.

Within each scored stratum, raw ligand ranking uses minus the native score. Every test pair, including experimental ties, has a row with score A minus score B and experimentally measured pK(B) minus pK(A). Predicted ties earn half credit on unequal experimental central values. The reliable threefold subset uses the frozen experimental pair register. A second sensitivity subset requires at least threefold separation and disjoint reported K-scale ±1 SD intervals for both ligands. Missing SDs make that sensitivity criterion unavailable. Inter-ligand SD propagation, where reported, assumes independent measurement errors and uses a first-order transformation.

The only learned readout is the unweighted fit pK = intercept + slope × (−score) on **training identities within the same assay, endpoint, receptor, budget, seed cohort and engine**. Both members of every reported test pair are outside that training set. Ranking always uses the raw native direction; a negative fitted slope stays visible in the calibration file. A/B fits need at least two training molecules with distinct scores. With two, the residual degrees of freedom are zero. pKi and pKd groups stay separate. D has no calibrated absolute or continuous pK prediction. The 95% descriptive percentile limits draw 4,096 bootstrap samples of whole held-out ligand identities and keep the trained coefficients fixed. Intervals describe test-set composition conditional on the fitted training set. The defined-draw count is reported for every metric. With one test ligand an absolute error remains observable and its empirical resampling interval collapses; it does not establish coverage for a new molecule.

For example, in BACE1 scaffold fold BACE1/CHEMBL2011981, four held ligands form five threefold-separated pairs, after two molecules supply the fit. Official/parent/stable/Halton correctly rank 1/1/4/0 on 4DJW and 2/2/0/3 on 4GID. The Halton test pKi MAEs for the train-only calibration are 5.66 and 9.53 respectively. These are enzyme Ki measurements in the secondary tier. For the direct FOLR1 pH 6.5 native-default scaffold holdout FOLR1/aminopterin, official/parent/stable/Halton give 2/2, 2/2, 0/2 and 0/2 threefold pairs. Only one ligand is left to train; no two-parameter pKd calibration can be estimated there.

The [test points](results/test_points.csv.gz), [identified training sets and coefficients](results/calibration_fits.csv.gz), [all test pairs](results/test_pairs.csv.gz) and [metrics with uncertainty and denominators](results/metrics.csv.gz) can be audited independently. From the repository root:

~~~bash
OPENBLAS_NUM_THREADS=1 python benchmarks/experimental_affinity/holdouts/verify.py
~~~

The verifier checks train/test membership globally by ligand, checks all published test predictions against the independent native compound tables, refits each calibration with Python's linear regression, recalculates rank correlations with SciPy, checks pair directions and denominators, then reproduces the complete output tables in a temporary directory.

## 用同测定的已知配体校准新化合物

在一个靶点、一个测定及一种端点内，给两个 CSV 都提供 `target,assay,endpoint,cid,smiles,native`。其中 `native` 是按相同受体和搜索协议得到的分数（kcal/mol）。参照配体另提供准确的 `nM` 数值；可选的 `relation` 列须为 `=`。端点支持 Ki 和 Kd。每个输入文件内按手性分子图去重，两边的分子图互不重叠。按骨架外推时，调用者还须从参照表排除查询骨架。至少两个有实测值的配体才能估计 docking 权重。

~~~bash
python tools/score_assay_series.py anchors.csv queries.csv > predictions.csv
~~~

[同测定预测工具](../../../tools/score_assay_series.py) 同时输出原生分、只用分子结构和实测近邻的估计 `chemistry_kcal`、以原生分为先验的残差校正 `calibrated_kcal`，以及从参照配体估计 docking 权重的 `weighted_kcal`。后面三项估计 $RT\ln(K/1\,\mathrm M)$，默认 298.15 K，可用 `--temperature` 调整。`anchors` 和 `best_tanimoto` 表示该查询的实验支持，`donor_weight` 是整个测定在这批参照配体上拟合的系数。使用半径 2、2048 位手性 Morgan 指纹、Tanimoto 相似度、单位核岭惩罚和自由截距。权重限制在 0 至 1，回归对权重平方施加 $(RT)^2$ 的惩罚。有一个参照配体时，保留原生分差并校正截距。

十靶点回顾性留双配体验证中，估计权重把同测定分差 MAE 从原生的 1.343 降至 1.030 kcal/mol，三倍强弱方向宏平均从 66.3% 升至 76.2%。单用分子结构与实测近邻得到 0.982 kcal/mol 和 72.1%。拟合权重使用了先前比较结果来设计，仍需新系列验证。

### 保留原生分差的绝对值校准

若目的是把原生分换到同一测定的能量尺度，可加 `--assay-offset`。参照配体的 $RT\ln(K/1\,\mathrm M)$ 与原生分之差的中位数写入 `assay_offset_kcal`，查询分数加上这个偏移后写入 `offset_native_kcal`。它使参照配体绝对误差之和最小。对共用一批参照的查询，原生分差和排序均保留。测定温度已知时用 `--temperature` 传入开尔文温度。不同测定应分别运行。仅有一个参照配体时，它的测量误差和对接误差会完整传给待预测的分子。

### 使用同系列在另一靶点上的配对实测值

在同一温度、pH 和测量方法下，可以将另一个靶点的配体测定表作为 `--reference-series reference.csv` 传给上面的命令。表的格式与 `anchors.csv` 相同，包含参考靶点上的原生分和精确 Kd 或 Ki。查询配体在目标靶点上留出，在参考靶点上需要有实测值。程序按规范化的分子图匹配，要求至少一个配体在两个靶点都充当已知参照。

对每个共同参照配体，计算目标与参考靶点之差，记实测能量差为 $dG$、原生分差为 $dS$。查询的 `reference_additive_kcal` 等于它在参考靶点的实测能量加上参照配体的平均 $dG$。`reference_cycle_kcal` 再加上查询配体的 $dS$ 减去参照配体的平均 $dS$。`reference_weighted_kcal` 将最后一项乘以从参照配体拟合、限定在 0 至 1 的斜率，`reference_weight` 给出斜率。单个参照时斜率为零。比较两个未知配体时，两者要从目标靶点的参照表中同时移除。

在一个六种碳酸酐酶亚型的回顾性 FTSA 系列中，按事先划分的化学亚组留出后，结合五个参考亚型预测的中位数，三种方法的分差 MAE 分别为 1.678、1.583 和 1.640 kcal/mol。同一单位系数在历史凝集素和激酶面板上均落后于只用配对实测的估计。工具同时输出各项，条件预测依赖参考靶点已经存在的实验结果。

### 按测定估计化学近邻的权重

在上述命令末尾加 `--assay-noise` 可输出 `noise_chemistry_kcal`（仅化学近邻）和 `noise_mixture_kcal`（在使用与不使用原生 docking 分之间作贝叶斯平均）。两者均对信号与噪声的比例积分。读取两份 CSV 时仅参照配体需要实测值。`mixture_prob_docking` 是两种候选模型中单位 docking 斜率的后验概率；`mixture_mean_signal` 是该混合模型的平均化学信号比例。这两个量描述模型对参照数据的解释，不能直接解读为实验误差或配体的结合概率。

在预先固定模型的 BPTF、EGFR、KEAP1、p38α、FAK、SYK 六靶点检查中，相对原化学近邻预测，`noise_chemistry_kcal` 的逐分子绝对 MAE 由 1.2125 变为 1.2079 kcal/mol，三倍强弱方向均为 64.3%。混合模型的绝对 MAE 为 1.2695 kcal/mol。在更早的七靶点上，噪声自适应化学预测的绝对误差略降，而三倍方向从 65.5% 降到 62.4%。按使用目的选择读数，距离相近的估计值应保留其精度限制。

### 用同一测定的类似物预测 pIC50

`python tools/score_assay_series.py anchors.csv queries.csv --ic50` 在同一靶点、同一项 IC50 测定内预测 `predicted_pIC50`。两表都需要 `target,assay,endpoint,cid,smiles`，`endpoint` 填 `IC50`。参照表另需 `nM`，只收精确的正浓度，若有 `relation` 列应填 `=`。两表请统一盐型、质子化及结构记录，待测分子应从参照中移除。此模式仅使用分子结构和实测参照，无需填写 `native` 或设置温度。

程序用手性 Morgan 指纹和上述带截距的核岭回归估计 $-\log_{10}(\mathrm{IC}_{50}/1\,\mathrm M)$。数值越高，达到半数抑制所需的浓度越低。`anchors` 和 `best_tanimoto` 分别给出参照数和最相近参照的结构相似度。只有一个参照时，所有查询得到该参照的 pIC50。不同底物浓度、读出方法或构建体的数据应分开输入。

```bash
python tools/score_assay_series.py anchors.csv queries.csv --ic50 --assay-offset
```

同一 IC50 测定有对接分时，加 `--assay-offset`，两表都需填写同一对接协议的 `native`（kcal/mol）。参照残差取 $RT\ln(\mathrm{IC}_{50}/1\,\mathrm M)-S$ 的中位数。输出保留 `predicted_pIC50`，另列原生分 `native`、截距 `assay_offset_kcal`、校准后的能量当量 `offset_native_kcal` 和表观效价 `offset_native_pIC50`。比较两个未知配体时，从参照表同时留出两者及各自的骨架，让两者共用该次截距。

有同一对接协议的原生分和同测定的已测配体时，可用 `--ic50 --assay-residual`。工具以固定权重 1 使用原生分，根据 Morgan 指纹的 Tanimoto 相似度拟合锚点实测能量当量与原生分之间的残差。它输出 `assay_residual_kcal` 与 `assay_residual_pIC50`，也保留纯化学的 `predicted_pIC50`。评估两个查询的分差时，将两者放在同一次调用中，并用同时留出其结构组的锚点表。该选项可与 `--assay-offset` 和 `--reference-series` 同时使用，各自的估计分列输出。

```bash
python tools/score_assay_series.py anchors.csv queries.csv --ic50 --assay-weighted-residual
```

加 `--assay-weighted-residual` 后，工具按参照配体估计原生分在残差模型中的权重。两表都须填写按同一对接协议得到的 `native`（kcal/mol）。输出保留 `predicted_pIC50` 和 `native`，新增 `assay_weighted_residual_kcal`（能量当量）、`assay_weighted_residual_pIC50` 和 `assay_residual_weight`。权重限制在 0 至 1，拟合沿用 Ki/Kd 系列的 Tanimoto 核与 $(RT)^2$ 权重惩罚。系数为 0 时采用纯化学预测，为 1 时采用固定权重残差预测。只有一个参照时按算法取 1，预测与固定权重相同。可同时传 `--assay-residual` 保留两种估计，或用 `--assay-offset` 和 `--reference-series` 输出相应对照。配对预测须共享同一批参照。

### 有另一靶点实测时估算 pIC50

```bash
python tools/score_assay_series.py anchors.csv queries.csv --ic50 --reference-series reference.csv
```

目标靶点的参照和查询须来自同一项 IC50 测定。参考表须来自另一靶点的一项可比较 IC50 测定，并含每个查询和至少一个共同参照配体的精确正浓度。程序用分子图匹配，三个表均需提供原生分 `native`（kcal/mol）。预测时从目标靶点参照表移除查询。评估留出的一对配体时，把两者的骨架组同时留出。

`predicted_pIC50` 仍为仅用目标测定的化学近邻预测。新增 `reference_measured_pIC50` 为参考靶点对查询配体的实测 pIC50。`reference_additive_pIC50` 用共同参照配体的平均实测差校正该值。`reference_docking_delta_pIC50` 再加入共同参照居中后的两靶原生分差，`reference_weighted_pIC50` 按共同参照拟合的 `reference_weight` 缩放这项修正。`reference_target`、`reference_assay` 和 `shared_anchors` 记录实际使用的参考。程序用 `--temperature` 把原生分差换到 pIC50 尺度，默认 298.15 K。输出是给定测定条件下的表观效价。也可同时请求同测定截距，此时两种算法各自输出。`--assay-noise` 适用于 Ki/Kd。

### 用实测分差缩放计算分

```bash
python tools/score_assay_series.py anchors.csv queries.csv --pairwise-l1-scale
```

两表均填写 `target,assay,endpoint,cid,smiles,native`，端点可为 Ki、Kd 或 IC50。参照表另填同一测定的精确 `nM` 值。至少两个参照配体的计算分须不同，查询与参照的分子图须分开。默认缩放 `native`，也可用 `--score-column` 指定两表中同一计算协议的 kcal/mol 列。例如将已有的水占位修正分填入 `water_joint`，再传 `--score-column water_joint`。程序会拒绝用标识字段、`nM`、`relation` 或 `observed_kcal_mol` 作计算分。自定义列的含义由调用者确认，查询表可只留下结构、测定标识和计算分。

工具先以 `--temperature` 把实测浓度比换为分差，再用非负斜率最小化参照配体两两分差的绝对误差。IC50 的换算值是效价分差的能量当量。每个查询的 `relative_score_kcal_mol` 以表中首个查询为零点，两个相对值相减得到校准分差。`raw_score_kcal_mol` 保留选择的未缩放分，`native` 保留原生分，`pairwise_l1_scale` 记录拟合斜率。此模式单独调用，输出仅用于比较分差。

两表的 `assay` 默认须相同。同靶、同端点的两个相容测定可显式加 `--allow-assay-transfer`。每张表始终只接收一个测定，系数只由参照表计算。用新测定评价时，先冻结参照和所用的计算分列。

### 同系列取代位置的相对评分

```bash
python tools/score_assay_series.py anchors.csv queries.csv --matched-position
python tools/score_assay_series.py anchors.csv queries.csv --matched-position \
  --reference-series reference-anchors.csv
```

两表都需要 `target,assay,endpoint,cid,smiles,analogue_group,position`。`analogue_group` 表示共享同一结构背景的一组配体，`position` 标记在各组重复出现的取代类别，例如 `ortho`、`meta`、`para`，也可以是一对固定的末端基团。参照表另需确值 `nM`。同一组中每个位置只出现一次，训练和查询不共用分子图或组名。每个查询组以其第一行的位置作零点。每个含查询组全部位置的训练组提供一份同测定分差，输出其均值 `matched_position_kcal_mol` 和训练组数 `training_groups`。该列用于相对效价，单位为 kcal/mol。

跨靶调用使用两个靶点各自的 Ki 或各自的 Kd，按分子图匹配训练表。预测方向为主靶减参照靶，再取查询位置相对零点的双差。参照表只用实测训练配体，查询无需任一靶点的实测值。以上两条命令也无需原生分。

指定 `--score-column native` 可追加原分分差与原分残差结果。跨靶时同时给 `--reference-queries reference-query-scores.csv`，其分子图与查询表对应，列中填参照靶原分。工具把训练分差的平均残差加到查询原分分差，原分倍率为 1。

人 IAP BIR3 的 F、Cl、Br、CF₃ 四个取代基依次整组留出。cIAP1 和 cIAP1−XIAP 的 12 个分差 MAE 分别为 0.349 和 0.308 kcal/mol，对应零分差基线为 0.845 和 0.885。XIAP 单靶的纯位置 MAE 为 0.429，零分差为 0.327。 [Sun 等的实测数据](https://doi.org/10.1021/cb400889a)

Webb 等的 SIK3 ADP-Glo IC50 系列用 `position` 标记三氟乙基仲酰胺和二氟氮杂环丁烷叔酰胺。每折同时留出一个 R 取代背景下的两种酰胺，另外五个背景的确值配对提供参照。六个留出分差的纯取代 MAE 为 0.255 kcal/mol，原生为 0.614，加原分残差为 0.665。纯取代预测六对方向全部正确。将纯取代用于同靶、同一 IC50 测定且有对应确值类似物的比较。缺少这样的参照时保留原生分。 [Webb 等的实测数据](https://doi.org/10.1021/acsmedchemlett.6c00199)

本地复跑输入和逐折命令在 PolyTamGen 工作区的 `code/results/development/selectivity/docking-scoring/fastdock-pro-independent-human-targets-20261204/data/cli-validation/sik3-matched-terminal-amide/receipt.json`。按收据进入每折目录并执行该折的 `argv`。使用 `--matched-position` 可单独得到纯取代分差，追加 `--score-column native` 时同时得到原分残差。
