# 两个真实搜索源码的亲和力、实耗与回归检验

保留稳定生产源码 1c672a8。研究候选 ceb7f910 在五靶八种子 80 格、旧互换 20 格的首姿均值分别为 2.768、2.450 Å，原差分对应 2.978、2.929 Å。80 格中定时盲重启也为 2.768 Å。原生默认和独立 CRBN 违反事前晋级条件。打散提议起点的对照 cc85dafd 与研究候选均从原差分源码 45b31ce 构建。两份本地原始提交可从 persistent_scout 中的 Git bundles 恢复。远端同树候选重新独立编译所得 ELF SHA-256 为 761cb3e484a33f9b6aa3b95603d26cce59f278efc0b4e0c32b5d0aac8b5c8cfe。[研究方案](PROTOCOL.md) · [真实构建、身份与重放](builds/) · [全部结构结果](../persistent_scout/)

## 固定同测定配对

冻结制备分母、实验标签、测定和随机种子沿用原协议。下表每格为同测定内实测相差至少三倍的配对正确数。名义预算用两枚种子首分的中位数。每个原始测量值、图、预测分数、连续分差与种子敏感性均见子目录。BACE1 的 26 对来自两个受体，每个受体贡献 13 对，两份受体的测量标签相同。

| 面板 | 分母 | 官方 | 父版 | 生产 | 原差分 | 收缩重启 | 持续槽 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 五靶固定面板，140 次搜索/源 | 187 | 93 | 93 | 90 | 103 | 102 | 100 |
| BACE1 同系列追加，24 次搜索/源 | 26 | 17 | 17 | 12 | 15 | 15 | 19 |
| KEAP1 SPR 六实体 | 12 | 5 | 5 | 4 | 3 | 3 | 4 |
| KEAP1 SPR 七图 | 18 | 5 | 5 | 4 | 3 | 3 | 4 |
| KEAP1 SPR 五个严格同图实体 | 9 | 4 | 4 | 3 | 3 | 3 | 3 |

持续槽固定五靶等权正确率 62.76%，两个上游 56.45%，生产 53.65%。删去单靶后，相对上游差值从 −2.64 至 +11.83 个百分点。140 项名义预算消耗 41.252 CPU 秒、42.510 累计进程墙钟秒、83,424 KiB 单进程峰值；三个阶段分别为 3,278,536 / 93,683 / 32,671 联合能量–梯度调用。BACE1 六配体 CHEMBL2015090 在两个受体都只有 3/14；4DJW 原生默认 1/14，计入独立的六个完整默认。追加六配体的两个受体为 8/13、11/13。第一次运行追加面板从只含配体的补充档案启动，24 项因缺少受体盒而退出。原始日志已保留，重制冻结受体及六图、验证输入散列后 24/24 重跑完成。[名义、原生默认与分层秩](affinity/fixed/) · [追加系列和受体配对](affinity/extension/) · [失败原件](failures/) · [KEAP1 三种分母](affinity/keap/)

WDR5 的旧协议有六个作者样本；本轮登记所称 12 个输入指六个样本乘两枚种子。保留历史敏感性中的 C1 CCD 备选图，使实际运行数为 14。样本交错、界限标签和不同 FPA/TR-FRET/SPR 分别处理。身份核实主分析的直接 SPR 仅一对，持续槽排对。Thr-FAM FPA 的唯一可分精确对排错，带界限的八对中七对正确。[每种方法、每次原生运行及连续分差](affinity/wdr/)

## 独立校准后的 CPU 和 E/G

两个 FABP4 互换方向用发现种子 293401 独立标定，确认种子为 293409、293419。每档三次、单核顺序运行。共 252 次原生作业，逐作业墙钟累计 271.570 秒，CPU 235.829 秒，峰值 558,400 KiB。独立从坐标重建 2,229 个排名。两个上游的被动计数器重现全部 19 个不同输入的原生发布池。实耗表区分仅 CPU 的可比性和同时满足 CPU 与三阶段总 E/G 的可比性。不同引擎中一次E/G的成本可以不同。

| 确认口径 | 通过格 / 4 | 通过格中持续槽 / 对照首姿均值 Å | 对应 Oracle 均值 Å |
|---|---:|---:|---:|
| 七源同时满足 CPU 与重复性 | 0 | — | — |
| 持续槽与打散来源，同时满足 CPU、E/G | 4 | 2.524 / 4.472 | 1.532 / 1.915 |
| 持续槽与定时盲重启，同时满足 CPU、E/G | 2 | 1.002 / 1.005 | 1.002 / 1.005 |

两格盲重启确认来自同一个方向。逐格的额外比较中，持续槽与父版的 CPU 闸门通过 4/4，加入 E/G 条件后为 0/4。资源表保存实际编译散列、发现目标、所有档位、确认重复取值和失败项。[成本原始数据及坐标](cost/) · [逐对资源与几何差值](cost/paired.csv)

## 复算及原生重放

从仓库根目录运行。Python 依赖与固定工具链见先前实验说明；新实验复用 RDKit 2025.09.3、Meeko 0.7.1、OpenMM 8.6.1、NumPy、SciPy、Gemmi 和 xlrd。完整原生力场复核用一个 OpenMM CPU 线程。汇总复算与重新执行 CLI 的命令如下。

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENMM_CPU_THREADS=1
python benchmarks/scout_validation/verify.py --all --native
python benchmarks/scout_validation/assays.py verify
python benchmarks/scout_validation/work.py verify
python benchmarks/scout_validation/pairs.py
# 在已包含结果的干净检出中，W 必须是尚不存在的输出目录。
python benchmarks/scout_validation/native_replay.py "$(git rev-parse HEAD)" "$W" "$OFFICIAL" "$PARENT" "$STABLE" "$SCOUT"
~~~

创建新实验时，在独立检出和空输出目录中按 assays.py 的 run 子命令分别运行 fixed、extension、keap、wdr，work.py run 的七个 ELF 顺序见该文件 ROLES。work.py observers 取单独空工作目录以及包含 official/vina、parent/vina 的已认证观察器目录。使用 gate_cost/build.py 重编三个基线，核验各源树、ELF、version 和 help；使用 round_search_nov29/build.py 从候选的独立干净检出重编。初次历史复算缺少化学依赖，在补齐同版本运行环境后完整复算通过。

新登记的 CRBN 两个批次各提供一对相差至少三倍的表观 Kd。验证了 56 个原生搜索输出。两个上游各排对一对，生产和持续槽均为零，原差分和定时重启均为两对。氘代富集样品的竞争测定、样品消旋、查询图对同位素的近似和跨批次敏感性在此单列。[独立测定的原始表、原生运行与重算](../scout_transfer/assay/)

## 原始提交与远端复核

远端证据提交 d61474f3ca22aff03eb675fbd4428858a0c738bf 与完整本地研究记录 c00ab817d6a281d25f9dac62240c572cf2771dfa 的文件树逐字节一致。实验登记、早期编译收据及部分日志引用本地提交号。随附增量 Git bundle 保存原始提交对象、并行父提交以及发布树中缺少的中间对象。包含远端证据提交的仓库可以用以下命令解析所有这些原始引用。

~~~sh
git bundle verify benchmarks/scout_validation/original_history.bundle
git fetch benchmarks/scout_validation/original_history.bundle refs/heads/scout-original-history
git diff --exit-code FETCH_HEAD d61474f3ca22aff03eb675fbd4428858a0c738bf
~~~

在干净远端检出中运行本页的全量复算与原生重放，无须先导入原始提交。逐次供体及收缩时序的独立检查已纳入全量入口。[附加诊断和 48 条时序记录](../persistent_scout/donors/) · [两个 CRBN 批次的逐种子分差](../scout_transfer/assay/seed_sensitivity.csv)
