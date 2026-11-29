# 搜索坐标更新对分子强弱排序的影响

在冻结的同测定面板上，输入刚体位置和方向、保留已局优内坐标的候选，把至少三倍实测差距的配对正确数提高到 110/187。两份上游均为 93，轮前生产为 90。在旧面板因配体数上限排除的全部六个 BACE1 类似物上，相同四臂分别得到 17、17、12、15 个正确方向，总数均为 26。两枚种子和两个受体下的方向表明，固定面板收益具有配对与受体依赖性。

## 同输入、同名义配额

每个引擎运行 140 次，五个靶点、九个测定–受体分层；每配体两枚冻结种子，各取首分，再以两种子中位数比较同一受体同一测定内的配体。实测 Ki/Kd 相差至少三倍的配对保留，其预测分差为较弱减较强，正值计正确，零计半分。三份基线的 420 个本轮发布坐标文件逐一复现上轮完整文件哈希。表中“种子分歧”含平分。

| 真实源码角色 | 正确方向 / 187 | 两种子均正确 | 两种子均错 | 种子分歧 | 五靶等权正确率 |
|---|---:|---:|---:|---:|---:|
| 官方 Vina | 93 | 59 | 59 | 69 | 56.45% |
| 原始 FastDock | 93 | 59 | 59 | 69 | 56.45% |
| 轮前生产 | 90 | 47 | 53 | 87 | 53.65% |
| 本轮候选 | 110 | 73 | 40 | 74 | 62.05% |

本轮候选对上游逐对改善 36、恶化 19，对生产改善 42、恶化 22。每靶内先对测定–受体等权，再对靶等权，留去任一靶，候选相对各上游提高 1.32 至 8.31 个百分点，相对生产提高 6.55 至 10.50 个百分点。这是五个已用于开发和回归的靶点的敏感性检查。不同受体与共享配体的配对有相关性。下表列出本轮候选的每个分层，四源的逐格版本及体系属性关联见 [assays.csv](frozen/assays.csv)。

| 靶点 / 测定 | 受体 | ρ | τ-b | ≥3 倍正确/比较数 |
|---|---|---:|---:|---:|
| ALK / Davis Kd | 7BTT | 0.738 | 0.643 | 16/19 |
| BACE1 / CHEMBL2015090 Ki | 4DJW | −0.429 | −0.200 | 5/14 |
| 同六配体同测定 | 4GID | 0.086 | 0.067 | 8/14 |
| BACE1 / CHEMBL2155063 Ki | 4DJW | −0.714 | −0.500 | 4/22 |
| 同八配体同测定 | 4GID | 0.905 | 0.786 | 21/22 |
| MAPK14 / Davis Kd | 1KV2 | −0.167 | −0.111 | 13/29 |
| 同九配体同测定 | 3GCP | 0.400 | 0.333 | 21/29 |
| RET / Davis Kd | 7DUA | −0.048 | −0.071 | 11/19 |
| TNK2 / Davis Kd | 7KP6 | 0.190 | 0.214 | 11/19 |

以两个受体比较同六配体的十四个方向，候选仅两对在两受体均对，九对方向随受体改变。另以完整原生默认参数盲搜 4DJW 同六配体、固定一枚种子，四臂为 1/14、1/14、1/14、2/14。候选的默认运行耗用 171.10 CPU 秒，生产为 88.95 秒。本面板没有证据支持等 CPU 的亲和力排序收益。[固定与默认逐对分差](frozen/pairs.csv) · [双受体](frozen/bace_receptor_pairs.csv) · [每种子分差](frozen/seed_margins.csv) · [精确骨架内排序](frozen/scaffolds.csv) · [靶点留一分析](frozen/target_blocks.csv)

## 六个追加类似物

对 CHEMBL2155063 的六个额外配体沿用相同阳离子环胍微态约定及配体制备程序。六者来自同一原始测定，其四种精确 Murcko 骨架与历史亲和力面板的 27 种均无完全相同项。四源全 96 次盲搜均完成；另从原始记录重新制备，六个输入和独立重建候选的全部 24 个发布池及分阶段 E/G 均复现。每个受体有 13 个三倍分离的配对。两个受体共用六个实测标签，合并计数有 26 条受体特异的方向。

| 受体 | 官方 | 父版 | 生产 | 候选 | 候选 ρ / τ-b |
|---|---:|---:|---:|---:|---|
| 4DJW | 7/13 | 7/13 | 10/13 | 5/13 | −0.314 / −0.200 |
| 4GID | 10/13 | 10/13 | 2/13 | 10/13 | 0.600 / 0.333 |

候选相对每份上游改善 3、恶化 5；比生产改善 9、恶化 6。两种子均正确仅 5/26。这个外推检验仅涉及已知药化系列内新增成员，无法代表新靶点或新家族。[原始记录身份、图与输入哈希](extension/panel.csv) · [分受体四源指标](extension/assays.csv) · [连续分差](extension/seed_margins.csv) · [骨架与覆盖核验](extension/verification.json)

## 刚体位置、方向与内部坐标的交互

保存候选的二次局优独立执行。选择下一次突变的出发点时，两组自由度都可以取接受提议的输入，也可以取其首次局优返回的坐标。沿用已公开的全输入原生对照，另外实跑两个混合和全返回对照。在旧亲和力面板上，两块都取输入为 103/187，刚体取输入、内部取返回为 110/187，刚体取返回、内部取输入为 107/187，两块均返回为 84.5/187。由四臂算出的配对信用交互和为 −29.5；其中平分贡献 0.5。两个混合臂各自相对全输入的增益无法相加来预测全返回。这里的非加性包含随机搜索反馈、发布的最低分选择，以及连续分差到方向的阈值变化。逐对保存了四个连续分差及其交互。亲和力上的第四臂为探索性补测，固定结构面板的四臂事前已冻结。[四臂逐对分解](factorial_pairs.csv) · [事前范围和补测说明](PROTOCOL.md)

## 成本与复现

旧固定输入的完整化学制备收据为 43.55 CPU 秒、79.18 墙钟秒、峰值 193180 KiB，由各臂共享。六个新增配体从原始测定记录重取、制备并核验，含解压与导入后的该阶段耗用 2.75 CPU 秒、6.19 墙钟秒、峰值 158956 KiB。本轮固定每臂 140 次从读入到发布的 CPU 秒依次为 190.91、78.96、37.44、43.84；逐进程墙钟之和为 218.15、79.13、37.56、60.98 秒，最大 RSS 为 710264、81244、34056、34084 KiB。候选首次/第二次/显式局优 E/G 为 3315149/64971/29914。两上游按发布哈希匹配了历史 280 个被动计数收据，并对本轮 48 个额外受体–类似物格及 12 个完整默认格重新运行同一被动计数器，340 个完整发布池均与裸 CLI 一致。各来源实际使用的默认或名义运行配置、CPU、墙钟、RSS 和 E/G 在各目录的 costs.csv 与运行包内。分阶段 E/G 已记录，本模块的亲和力逐进程时钟覆盖装载到发布；另见本轮结构面板的分阶段时钟。历史化合物制备时钟与当前对接不构成同机连续计时。[制备](../cumulative/affinity/results/preparation.json) · [逐作业](frozen/runs.csv) · [上游分阶段 E/G](upstream_counts.csv)

从仓库根目录运行下列命令。离线核验需要 Python 3.12、NumPy、SciPy 和 xlrd。新配体重新制备使用 RDKit 2025.09.3、Meeko 0.7.1、OpenMM 8.6.1、PDBFixer 1.12。设 W 为新的绝对工作路径，OFFICIAL、PARENT、STABLE 分别为 transition_round/builds.json 三个已核验二进制，CANDIDATE、CONVERSE 为 round_search_nov29 的两个真实构建，PREIMAGE 为上述旧全输入构建。输入依赖和完整来源见 geometry_comparison/affinity/sources.json。

~~~sh
D=benchmarks/round_affinity_nov29
R=benchmarks/cumulative/affinity/run.py
export OPENBLAS_NUM_THREADS=1 OPENMM_CPU_THREADS=1
python "$D/analyze.py"
python "$D/counters.py"
python "$D/repeat_extra.py"

python "$R" "$W/frozen" --prepare
python "$D/extra.py" prepare "$W/extra"
for role in official parent stable candidate; do
    case "$role" in
        official) exe="$OFFICIAL" ;;
        parent) exe="$PARENT" ;;
        stable) exe="$STABLE" ;;
        candidate) exe="$CANDIDATE" ;;
    esac
    python "$R" "$W/frozen" --engine "$role" --binary "$exe" --stage nominal default --jobs 1
    python "$D/extra.py" run "$W/extra" "$role" "$exe"
done
python "$R" "$W/converse" --prepare --engine candidate --binary "$CONVERSE" --stage nominal --jobs 1
python "$D/returned.py" "$W/returned" "$PREIMAGE"
python "$D/analyze.py" --pack "$W/frozen" "$W/extra" "$W/converse" "$W/returned" --write
~~~

独立复算从压缩包的原始 PDBQT 及两篇药化研究的测定档案、Davis Kd 工作簿重建排序、计数和分差，并核对 ELF 身份；重做真实对接会产生本机的新时钟。上游计数器依照 transition_validation/counters/build.sh 构建，再在两个新工作目录重复上述两个上游的额外 24 格与默认 6 格，使用 counters.py --pack EXTRA_COUNTER_WORK DEFAULT_COUNTER_WORK --write 归档。全返回/反向混合的归档由旧版通用运行器以 candidate 槽存储，真实角色和哈希在各自的 verification.json、构建收据或原始包中给出。
