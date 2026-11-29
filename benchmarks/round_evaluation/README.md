# 更新种群后的原生搜索、同测定排序与六源实际成本

几何收缩触发的更新在旧两种子双向交叉上把首姿均值从原差分的 2.929 降到 2.619 Å，五个原生默认却从 2.764 升到 2.989 Å。默认池 Oracle 从 2.116 降到 1.433 Å，首姿与 Oracle 的平均差从 0.648 增至 1.556 Å。对于相同五个作业，候选共消耗 139.88 CPU s，既有差分记录为 27.92 CPU s。默认协议固定工作参数；实际执行的函数及梯度评估会随搜索轨迹改变。[实际源码与 CLI](native/) · [分阶段计数与配对分差](comparison/) · [事前方案](PROTOCOL.md)

|冻结结构面板（每源），Top-1 / Oracle，Å|官方和父版|稳定生产|原差分|收缩更新|
|---|---:|---:|---:|---:|
|同晶，20 格|6.794 / 5.047|6.792 / 5.140|6.003 / 4.208|6.011 / 3.921|
|两种子交叉，20 格|2.863 / 2.482|5.405 / 3.959|2.929 / 2.212|2.619 / 2.231|
|原生默认，5 格含既有独立补全|2.372 / 1.345|2.701 / 1.270|2.764 / 2.116|2.989 / 1.433|
|九靶交叉，36 格|3.961 / 3.027|5.739 / 4.259|3.986 / 2.751|3.813 / 2.598|
|旧 DPP4 交叉，16 格|6.928 / 4.635|8.873 / 6.212|8.186 / 5.771|8.182 / 5.478|

旧 CPU 标定配额的另 20 格，官方、父版、生产、差分、更新的 Top-1 依次为 4.709、2.536、3.890、2.697、2.163 Å；这些配额没有在本轮重新证明为等耗。完整固定 65 格共 520 个实际发布模式；独立坐标复算最大差 8.89×10⁻¹⁵ Å。候选全部固定作业的 hunt / 保存前局优 / 显式精修共 45,170,722 / 1,727,207 / 13,790 次 E/G，171.59 CPU s，172.97 累计进程墙钟秒，峰值 63,128 KiB。11 个已披露家族的回归重跑共 108 格、970 个发布模式。九靶汇总包含固定面板的双向格，报告之间存在样本重叠。各家族未制备项、原分母、逐格配对和完整分位见明细。[固定坐标和命令](fixed/) · [旧外检、制备排除与汇总](disclosed/) · [完整分布与配对](comparison/)

## 共同受体、图和评分下的 KEAP1 覆盖诊断

对 KEAP1 两个可评受体方向和四枚冻结种子，将六个来源各自已发布的每一个模式交给生产版的同一固定配体图评分器。保持原图、全体重原子坐标、刚性受体和盒，在条件相同的图上调用 Vina 的 score(0.0)，以相同的零游离内部能量参数作排序。池内和来源并集按同一确定性规则决胜。全部 432 个模式均处于共同定义域。48 个单来源池的第一名全部仍是原排名第一。8 个并集的 Oracle 均值为 2.367 Å，5/8 包含 ≤2 Å 的发布模式；共同评分选出的首姿均值为 3.184 Å，4/8 ≤2 Å。同一坐标可能由多个来源重复发布；并集中相同能量的并列数在逐格表保留。[差异诊断的登记](KEAP1_RERANK.md) · [每个模式及真实评分日志](keap1_rerank/)

|来源|4IQK 配体 → 4XMB 受体 Oracle|4XMB 配体 → 4IQK 受体 Oracle|两方向覆盖 ≤2 Å|
|---|---:|---:|---:|
|父版|3.151|2.775|3/8|
|原差分|4.192|5.381|0/8|
|盲定时更新|4.192|5.367|0/8|
|收缩更新|4.192|5.367|0/8|

两个更新规则几乎没有补回第二个方向的几何缺口。对已发布的原差分、盲定时、收缩更新池，任何仅交换排名的选择器均不能在这八格返回 ≤2 Å 姿势。只观察已发布池无法区分未发现、发现后丢弃以及精修后偏离；worker 最小化轨迹另存于搜索实验。评分采用固定经验参数，无温度或化学势权重；未定义两相自由能。[轨迹与命中归因](../exploration_allocation/)

原生默认还给出相反的诊断。FKBP1A 的 1FKG→1FKH 中，原差分 9 个发布模式的 Oracle 为 4.575 Å、Top-1 为 5.586 Å；收缩更新已把 1.259 Å 的近姿送到第 3 名，但它的原生分数 −7.416 仅比 6.725 Å 错姿的 −7.461 高 0.045。该格的覆盖明显改善，排序损失却增加。盲定时的首姿为 2.499 Å，Oracle 为 1.395 Å。这个格贡献了五个原生默认中相对原差分最大的 Top-1 退化。[逐排几何误差与分数](fixed/ranks.csv)

## 同测定 Ki / Kd

固定 140 项、六个原生默认、24 个额外类似物和 14 个 KEAP1 盲搜均已用本轮真实候选完成。固定 187 个相差至少三倍的配对，官方 / 父版 / 生产 / 原差分 / 更新为 93 / 93 / 90 / 103 / 102。BACE1 同六个配体在 4DJW 的名义预算得到 3/14，ρ = −0.771，τ-b = −0.600；在 4GID 得到 11/14，ρ = 0.771，τ-b = 0.600。4DJW 的六个原生默认作业得到 1/14，ρ = −0.886，τ-b = −0.733，用时 119.77 CPU s。六个额外类似物在两个受体分别 5/13、10/13，合计仍为 15/26。固定 140 个名义预算作业耗费 41.49 CPU s，42.17 累计进程墙钟秒，峰值 81,056 KiB；E/G 为 3,247,379 / 127,179 / 32,332。计分、并列、缺失和三倍分差沿用冻结规则。[逐分子原始分数、实验值、秩和配对差](affinity/fixed/) · [额外类似物](affinity/extension/)

同一 KEAP1 直接 SPR，在按作者实验实体核验的六个配体上获 3/12，ρ = −0.771，τ-b = −0.600；数据库七图敏感性为 3/18，作者 CSV 完整图五配体为 3/9。与原差分一致。三份对照使用此前已验证的相同哈希和原生坐标；fixed/verification.json 中的 75 个上游复跑对应前一轮的档案。本轮重新编译三个真实源并再跑五源原生默认，还用前轮四个 ELF 独立重放 KEAP1/USP7 指定种子的 20 个结构作业，180 个模式的输出哈希全部一致。场景内源间差异、受体敏感性、两种子连续分差、相关配对与系列层级均在各表保留。[六图主分析及两套敏感性](affinity/keap/) · [SPR 来源与化学身份](../reconstruction_controls_round/KEAP1_ASSAY.md)

## 独立时钟确认与近似等耗比较

用两组 FABP4 交叉方向和发现种子 291401 的实测 CPU 标定六个引擎；以官方 cap 12000 为锚，每次取三个固定 CPU 核顺序重复的中位数。先冻结各源配额，再运行 291409 和 291419。210 个原生作业均完成，1,812 个发布模式；18 个不同的上游运行条件各对应三个原生重复，使用被动计数器逐个再次得到逐字节相同坐标。六方同时通过注册 CPU 标准的格数为 1/4，前三格均出现官方重复极差比超标，其中一格还出现候选/父版中位 CPU 比为 1.31。两更新算法之间的 CPU 和 E/G 双标准通过 4/4，E/G 比值介于 0.9968–1.0115。四格仅来自一个靶点，两个方向的共轭配体也不同。[全部标定、确认、原始命令与时钟](cost/)

|方向|确认种子|六方 CPU|盲定时 Top-1，Å|收缩更新 Top-1，Å|
|---|---:|---|---:|---:|
|2NNQ → 3FR2|291409|未通过|3.828|5.271|
|2NNQ → 3FR2|291419|未通过|6.023|3.868|
|3FR2 → 2NNQ|291409|未通过|1.005|1.004|
|3FR2 → 2NNQ|291419|通过|0.987|1.007|

后两格数值接近。只有最后一格支持六方在本次实际 CPU 下同时比较；官方、父版、生产、差分、盲定时及收缩更新的首姿约为 5.28、0.99、1.00、0.83、0.99、1.01 Å。另两枚旧种子的时钟确认保持计入前轮独立的 1/8；两轮采用不同程序与配额。[前轮确认](../reconstruction_controls_round/confirmation/)

## 复算

在仓库根目录运行。主核验从原始坐标、评分日志和实验标签复算；命令不重估历史时钟。原生重跑与重新计时使用单独检出和新的工作目录，避免覆盖已归档实验。

~~~sh
export OPENBLAS_NUM_THREADS=1 OPENMM_CPU_THREADS=1 OMP_NUM_THREADS=1
D=benchmarks/round_evaluation
python "$D/verify.py"
git fetch --no-tags https://github.com/ccsb-scripps/AutoDock-Vina.git 8eb40404f4f45608acb3b01427587ac049f27c1f
git fetch --no-tags origin e54ab53d95ff16f0576901d79d30cc6dc75b8219
python "$D/native.py" source
~~~

另从独立的干净检出取得已推送候选 e54ab53，使用相同工具链全量重新编译，再重复五靶八种子 80 个结构格。新 ELF 的 SHA-256、80 个完整坐标池、720 个模式的分数与几何误差、80 组各三阶段 E/G 计数与第一次实验逐项相同。[独立构建](builds/remote_candidate.json) · [原生重复](clean_eight/)

从源重新构建三个基线使用 benchmarks/gate_cost/build.py，固定研究 ELF 从各登记源用 benchmarks/round_search_nov29/build.py 构建。官方源档的 63 个源码文件的 Git blob 全部与标签提交逐项相同。先在单独检出中移开本轮已归档输出，按以下顺序重做新作业。INPUT_ROOT 为包含 expanded KEAP1/4IQK 的结构解包目录；W 为全新的绝对路径，BIN 为收缩更新 ELF 的绝对路径，BASE 包含 official、parent、stable 的 vina。

~~~sh
python benchmarks/rebaseline_search/fixed.py preimage "$BIN" "$W/pose" "$D/fixed"
python "$D/disclosed.py" run "$W/disclosed" "$BIN"
python "$D/disclosed.py" summarize
python "$D/summarize.py" --write
python benchmarks/cumulative/affinity/run.py "$W/aff/fixed" --prepare
python benchmarks/round_affinity_nov29/extra.py prepare "$W/aff/extension"
python benchmarks/reconstruction_controls_round/keap1_assay.py prepare "$W/aff/keap" "$INPUT_ROOT/KEAP1/4IQK"
for part in fixed extension keap; do python "$D/affinity.py" run "$W/aff" "$BIN" "$part"; done
python "$D/native.py" run "$W/native" "$BASE/official/vina" "$BASE/parent/vina" "$BASE/stable/vina" "$DE" "$BIN"
python "$D/resource_match.py" run "$W/clock" "$BASE/official/vina" "$BASE/parent/vina" "$BASE/stable/vina" "$DE" "$BLIND" "$BIN"
python "$D/upstream_counts.py" collect "$W/observer-runs" "$OBSERVER_BINS"
bash benchmarks/cumulative/common_reference/build.sh "$BASE/stable/obj" "$BOOST_PREFIX" "$W/fixed-probe"
python "$D/keap1_rerank.py" "$W/fixed-probe"
~~~
