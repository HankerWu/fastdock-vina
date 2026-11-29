# 人源同测定强弱排序与实际 CPU 对照

候选在每条轨迹维护八个局部优化的种群成员，从三个供体生成平移、旋转及扭转联合提议，能量仍由同一套 Vina 势给出。冻结面板比较每个分子两枚种子发布的首分中位数。在实际 Ki/Kd 相差至少三倍的 187 对中，官方、FastDock、轮前生产、研究候选分别答对 93、93、90、103 对。相对每个上游，候选有 38 对由错转对、28 对由对转错。相对生产有 37 对改善、24 对恶化。五靶等权（靶内各测定–受体等权）分别为 56.45%、56.45%、53.65%、65.20%。逐一删去一靶，候选相对各上游的差异介于 +3.04 与 +15.68 个百分点。配对共享配体与受体，这个范围描述小样本敏感性。候选在两枚种子都正确的有 70 对、都错 63 对，其余 54 对种子间方向不一致或包含平分。[完整分子对差值](fixed/seed_margins.csv) · [靶点留一](fixed/target_blocks.csv) · [精确骨架分层](fixed/scaffolds.csv)

| 测定 | 受体 | 候选 ρ | 候选 τ-b | 候选 ≥3 倍方向 |
|---|---|---:|---:|---:|
| ALK Davis Kd | 7BTT | 0.524 | 0.429 | 14/19 |
| BACE1 CHEMBL2015090 Ki | 4DJW | −0.771 | −0.600 | 3/14 |
| 同六配体同测定 | 4GID | 0.829 | 0.733 | 12/14 |
| BACE1 CHEMBL2155063 Ki | 4DJW | −0.571 | −0.357 | 3/22 |
| 同八配体同测定 | 4GID | 0.690 | 0.429 | 17/22 |
| MAPK14 Davis Kd | 1KV2 | −0.250 | −0.111 | 13/29 |
| 同九配体同测定 | 3GCP | −0.350 | −0.278 | 10/29 |
| RET Davis Kd | 7DUA | 0.333 | 0.214 | 14/19 |
| TNK2 Davis Kd | 7KP6 | 0.738 | 0.571 | 17/19 |

另以首枚种子、同一 CPU 和 4DJW 原生默认盲搜六个配体。三份基线均为 1/14，候选为 0/14；全部六配体的 Spearman ρ = −1。举例而言，最强的 5.4 nM 配体得 −8.408，最弱的 6000 nM 配体得 −9.858。两者方向和量级只描述此受体下给定引擎的排序失配。换用 4GID 后名义预算的比较改善很大；单测定不同受体须分别报告。[默认全部分数](fixed/ligands.csv) · [4DJW/4GID 同对差值](fixed/bace_receptor_pairs.csv)

六个已披露的同系列 BACE1 追加类似物在本轮按既定微态从原始测定再制备，6/6 个 PDBQT 的哈希均复现。两个受体各有 13 对，候选分别 5/13 和 10/13。四源合计 17/26、17/26、12/26、15/26；按实际配对，相对 upstream 有 3 对改善、5 对恶化。固定 187 对与追加 26 对具有不同分母与用途。面板只含五个已见人源靶点，没有用此数据得到任何相对或绝对结合自由能。[全部受体、测定和强弱差](extension/assays.csv) · [逐种子连续分差](extension/seed_margins.csv)

## 原始来源、运行与资源

官方、FastDock 父版和轮前 Pro 均从原提交再次编译，全 ELF、版本、帮助和高级帮助均与已发布身份一致。三个原生 CLI 重新执行了同一六配体在两个受体、两个种子上的全部 72 个格，加上每源一项原生默认，75/75 个完整坐标池逐字节复现。四源汇总沿用了这三个散列对应的既有完整冻结、默认和同系列原生坐标与计时。本轮从候选的真实 CLI 新执行全部 140 个冻结、6 个完整默认和 24 个追加搜索。分析逐行核对原始 ChEMBL Ki 记录、Davis Kd 表格及全部首分、受体内配对、秩与并列处理。[三个新构建](rebuild/) · [新基线坐标与日志](baseline_replay.tar.xz) · [固定池和时钟](fixed/) · [同系列池和时钟](extension/) · [上一轮配套上游 E/G](../round_affinity_nov29/upstream_counts.csv)

候选 140 项名义预算的初次局优、保存前局优和发布显式精修 E/G 分别为 3,210,411、156,761、32,466；进程 CPU 总和 39.985 秒、逐进程墙钟总和 50.101 秒，wait4 观测的单进程峰值 RSS 为 80,444 KiB。六个完整默认对应 9,990,081、90,367、1,484 E/G，23.795 CPU 秒。各进程包括读入、格点、搜索、精修与写出。作为定位参考，上轮生产的相同 140 个输入耗用 37.438 CPU 秒，上游为 190.908 和 78.961 秒；它们来自此前运行，墙钟及 RSS 不具备匹配控制。本轮六个新增类似物重制 2.349 CPU 秒、2.354 墙钟秒、159,148 KiB。共享的冻结面板配体与受体制备成本见历史[原始制备收据](../cumulative/affinity/results/preparation.json)。

## 前瞻人源 KEAP1 直接结合测定

从 Tran 等的重组人源 Kelch 结构域（321–609）直接 SPR 测定 CHEMBL4376062 读取全部 29 条 ChEMBL 行，其中 21 条为定量 Kd，另 8 条只有定性活性。21 条中 10 条是界限，11 条是精确 nM 值；依照事前约定再排除两个寡肽、一个立体中心未指定化合物及 4IQK 晶体配体本身，得到按 ChEMBL 图定义的 7 个候选小分子、6 个精确 Murcko 骨架，与历史固定 47 配体的 27 个骨架无完全相同项。所有标签属于同一直接 SPR 测定。原作者补充材料进一步澄清其中两项化学身份，见下表。亲和力和结构外检用同一 KEAP1 家族。二者按不同终点报告。[原始论文](https://doi.org/10.1021/acs.jmedchem.9b00723) · [原始测定的 ChEMBL 条目](https://www.ebi.ac.uk/chembl/explore/assay/CHEMBL4376062) · [29 条逐行去留](keap1/screen.csv) · [事前方案](KEAP1_ASSAY.md)

| KEAP1 亲和力，每配体两种子 | 官方 | 父版 | 轮前生产 | 种群候选 |
|---|---:|---:|---:|---:|
| 主分析 6 个已核实实体，≥3 倍 / 12 对 | 5 | 5 | 4 | 3 |
| 主分析 Spearman ρ | −0.371 | −0.371 | −0.600 | −0.771 |
| 主分析 Kendall τ-b | −0.200 | −0.200 | −0.333 | −0.600 |
| ChEMBL 七图，≥3 倍 / 18 对 | 5 | 5 | 4 | 3 |
| 作者 CSV 精确图五个，≥3 倍 / 9 对 | 4 | 4 | 3 | 3 |

作者的 SPR 数据表逐项验证了 7 个原始输入的浓度单位和数值。作者补充合成说明 S3 明确指出化合物 9 以不可分离的两种非对映异构体混合物测定；ChEMBL 给出其中一种的立体图。按事前“确定立体化学的单一小分子”条件移除。作者 CSV 对化合物 5 的一个羧酸臂少写一个氧，但实际实验样品的 NMR 图 S24 明确画出两个羧酸。主分析保留与 S24 一致的 ChEMBL 二酸结构；另行保留只接受与作者 CSV 完整 InChIKey 一致的五配体结果。6 个主分析配体共有 5 个精确骨架；唯一包含两个分子的骨架，其实测值为 320 与 190 nM，低于三倍分离线。去留依据为同一测定的化学身份；全部原生运行均保存。论文资料在实验后独立核查，三组分母均完整公开。[6 配体主分析](keap1/primary/) · [5 配体敏感性](keap1/exact_csv/) · [图、化合物编号和逐项实验值](keap1/primary_source_facts.csv) · [作者定量 CSV，SPR 列](https://doi.org/10.1021/acs.jmedchem.9b00723.s002) · [作者合成和 NMR 资料 S3、S24](https://doi.org/10.1021/acs.jmedchem.9b00723.s001)

56 个盲搜全部完成。每个 RSS、CPU、墙钟与发布坐标见[实测文件](keap1/)。两个上游在另外 28 个被动计数进程逐个再现裸 CLI 的整个输出。与原始图固定同一互变异构体，游离羧酸用羧酸根，微态和脱溶剂化的不确定性会影响这一带电界面的可解释性。56 个原生池验证 四源共 84 个连续分差；结论范围是该受体、这组输入、两枚种子、这个预算。从独立干净检出重新制备七份配体，全部输入、独立重编引擎的 14 个完整发布池和三阶段 E/G 逐项复现。SPR 记录取论文作者的拟合结果。

## 同机实耗的两轮独立确认

在 FABP4 两个交叉方向，固定官方 12,000 名义预算，以发现种子 291101、每源三次实跑标定其他三源。随后四个确认格均因官方三次重复的 CPU 极差比超标而失败（1.838、1.370、1.484、1.297，阈值 1.25）。新登记的一次复测保持发现目标、四源预算和所有判据，增加两枚新种子、48 个独立原生进程。4 格通过 1 格，两次确认合计 1/8。在唯一满足全部实耗判据的 3FR2→2NNQ、291257 上，首姿误差分别是 5.280、1.004、1.001、5.672 Å，发布池 Oracle 分别是 4.583、1.004、1.001、4.578 Å。搜索找到的最低误差池与首分次序对最终分差各有贡献。初轮和复测保留了失败格的全部坐标、分阶段 E/G 和逐进程成本。一次已确认的运行无法说明普遍等成本排序。[初次 135 个运行](cost/) · [额外确认登记](COST_CONFIRMATION.md) · [48 个确认运行](confirmation/)

## 复算

在仓库根目录运行；CANDIDATE 为源码 c94f3c0 修改后的真实 CLI，BASE_BINS 包含 official、parent 与 stable 子目录，其精确 ELF 摘要在固定和追加验证 JSON 中。已冻结工具链使用仓库历史配套 Boost 运行库、C++、SciPy、NumPy、xlrd、RDKit、Gemmi 等，重制新增配体还需 Meeko 0.7.1 与 OpenMM。观察器构建及其被动计数方式在 transition_validation/counters/build.sh。

~~~sh
D=benchmarks/reconstruction_controls_round
S=456baf10ee08b43898ac8ba7a68a4560dc6820ac5d5b6e06af0e6d2444a6892c
OPENBLAS_NUM_THREADS=1 python "$D/verify.py"
# 或分别复核各实验
OPENBLAS_NUM_THREADS=1 python "$D/assay_round.py" verify "$S"
OPENBLAS_NUM_THREADS=1 python "$D/time_panel.py" check
python "$D/cost_counts.py"
python "$D/confirm.py"
python "$D/cost_counts.py" --panel confirmation
python "$D/keap1_assay.py" check
python "$D/keap1_counts.py"
python "$D/keap1_primary.py"
# 可选择从原作者附件验证每个数值、图身份证据和供应文件哈希。
curl -fL https://ndownloader.figshare.com/files/17436197 -o "$W/author.csv"
curl -fL https://ndownloader.figshare.com/files/17436194 -o "$W/methods.pdf"
python "$D/keap1_primary.py" --author-csv "$W/author.csv" --author-pdf "$W/methods.pdf"
~~~

全新运行使用新的绝对路径 W 与 CLOCK。先通过 gate_cost/build.py 从源重建 BASE_BINS；BOOST 为可用且与历史构建相符的 Boost 前缀。用于基线独立重放的 24 个名义格和 1 个默认格预先固定，论文标签仅在运行结束后交给评估器。写入归档的命令用于单独检出，以免覆盖已提交的原始运行收据。

~~~sh
for role in official parent stable; do
    python benchmarks/gate_cost/build.py "$role" "$BASE_BINS" "$BOOST" "$D/rebuild" --jobs 1
    python "$D/assay_round.py" controls "$W/replays" "$BASE_BINS/$role/vina" "$role"
done
python benchmarks/cumulative/affinity/run.py "$W/fixed" --prepare
OPENMM_CPU_THREADS=1 python benchmarks/round_affinity_nov29/extra.py prepare "$W/extension"
for stage in nominal default extension; do
    python "$D/assay_round.py" candidate "$W" "$CANDIDATE" "$stage"
done
python "$D/assay_round.py" pack "$W" "$S"
python "$D/assay_round.py" verify "$S" --write
mkdir -p "$W/structure"
tar -xf benchmarks/landscape_reconstruction/inputs.tar.xz -C "$W/structure"
python "$D/keap1_assay.py" prepare "$W/keap" "$W/structure/KEAP1/4IQK"
for role in official parent stable; do
    python "$D/keap1_assay.py" dock "$W/keap" "$BASE_BINS/$role/vina" "$role"
done
python "$D/keap1_assay.py" dock "$W/keap" "$CANDIDATE" candidate
python "$D/keap1_assay.py" pack "$W/keap"
python "$D/keap1_assay.py" check --write
python "$D/keap1_counts.py" --observers "$OBSERVER_BINS"
# 在这个专用复现检出中，把已有实耗收据暂存到 W 后再跑，这样新测量会有独立目录。
mv "$D/cost" "$W/archive-cost"
mv "$D/confirmation" "$W/archive-confirmation"
python "$D/time_panel.py" run "$CLOCK" "$BASE_BINS" "$CANDIDATE"
python "$D/cost_counts.py" --collect "$CLOCK-observers" "$OBSERVER_BINS"
python "$D/confirm.py" --run "$CLOCK-confirm" "$BASE_BINS" "$CANDIDATE"
python "$D/cost_counts.py" --panel confirmation --collect "$CLOCK-confirm-observers" "$OBSERVER_BINS"
~~~
