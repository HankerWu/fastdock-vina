# 从多个受体构象计算亲和力评分

`tools/score_receptor_ensemble.py` 调用 FastDock Vina Pro 对同一个配体、同一个搜索盒分别搜索受体 PDBQT。亲和力评分需要至少两个状态。准备受体时把所有结构配准到同一坐标系，并对齐链、辅因子和原子类型的制备规则。显式水 MD 可以提供已选定的构象及其占比，也可以用静态实验结构。轨迹、建系和构象选择在调用前完成。使用 Linux 和 Python 3.10 以上版本。

配置为 JSON，PDBQT 路径相对于配置文件。盒中心与边长单位为 Å。下面给出复算历史预算的例子，输入文件按实际位置填写。

```json
{
  "static_receptor": "static.pdbqt",
  "states": [
    {"receptor": "md0.pdbqt", "population": 0.4},
    {"receptor": "md1.pdbqt", "population": 0.6}
  ],
  "ligand": "ligand.pdbqt",
  "center_A": [27.8851, -11.0867, 23.4674],
  "size_A": [26, 26, 26],
  "seeds": [61981, 82217],
  "static_repeat_seeds": [61983, 82219],
  "sensitivity_populations": {"replica_1": [0.6, 0.4], "replica_2": [0.2, 0.8]},
  "exhaustiveness": 8,
  "max_evals": 100000,
  "energy_range": 100,
  "receptor_preparation": {"source": "record of receptor preparation and MD cost"}
}
```

```bash
python3 tools/score_receptor_ensemble.py example.json --vina "$VINA" \
  --revision "$VINA_REVISION" --mode both --static-repeat --out "$RESULT"
```

| 选择 | 每个主种子的搜索 | `scores.json` 中的输出 |
|---|---|---|
| `--mode static`（包装工具默认） | 静态受体 `2 × exhaustiveness` 轨 | 原生首位分 `native` 和该静态姿势池 |
| `--mode affinity` | (N) 个状态各 `exhaustiveness` 轨 | 各首位原生分与五种分数组合 |
| `--mode both` | 静态和亲和力独立执行，各 `N × exhaustiveness` 轨 | 静态姿势池、静态分和多状态评分 |
| `--static-repeat`（两态配置） | 同一静态受体各 `exhaustiveness` 轨，两次使用不同种子 | 按配置中的状态占比合并为 `static_repeat` |
| `--cross-seed-affinity`（两态配置） | 复用已有的四个单状态搜索 | `scores_kcal_mol.cross_seed_equal` |
| `--state-contrast-weight W`（两态配置） | 复用已有的四个单状态搜索 | `scores_kcal_mol.state_contrast` |
| `--reference-run DIR` | 运行查询分子，复用参考分子的既有状态搜索 | `same_assay_reference` 下的分差、校准分和参考费用 |

`exhaustiveness` 默认 8，表示每个状态的轨数。`max_evals` 默认为 0，沿用原生估计的每轨上限。`num_modes` 默认 9，`energy_range` 默认 3 kcal/mol，`temperature_K` 默认 298.15。静态模式只需静态受体。亲和力模式要求至少两份受体与总和为 1 的非负占比。`--static-repeat` 另外要求静态受体、两份状态的占比及逐个匹配主种子的新种子。只做静态与静态重复时，`states` 中只填占比即可。`--workers` 并发执行单 CPU 搜索，默认为 1。

亲和力评分默认让每个状态使用相同的主种子。可在任一状态添加 `"search_seeds": [61983, 82219]`，按顶层 `seeds` 的顺序逐个指定该状态的搜索种子。数组须与 `seeds` 等长，元素为互不重复的正 32 位有符号整数。两个状态可以引用同一份 PDBQT，再为第二个状态指定独立种子，以相同总预算比较同一受体的两次搜索。`scores.json` 的 `primary_seed` 用于配对，`seed` 和原生收据记录该次搜索的实际种子。这个字段用于亲和力评分分支，静态搜索与 `--static-repeat` 使用各自的种子设置。

在同一次运行内，使用完全相同的受体文件、实际种子和原生参数的搜索只执行一次。若静态受体也是第一个亲和力状态，两者的首个 8 轨搜索可以共用姿势和执行收据。共享行通过 `physical_arm` 和 `physical_primary_seed` 标明首次执行所属的分支与种子组。逐分支的 `cost_by_arm` 保留各方法的逻辑轨数和对应搜索时间，计算实际消耗时读去重后的 `physical_cost`。

如果运行意外停止，目录中已有 `resolved_config.json` 且尚未写出 `scores.json`，用原命令和原输出目录加 `--resume`。工具核对解析后的参数、配体、受体、软锚和可执行文件身份，只提交缺失的物理搜索。已有原生收据通过文件核对后才复用，失败和超时收据保留原状态。运行完成时一次发布 `scores.json`，其中 `recovery` 报告本次复用和新执行的物理搜索数，搜索行的 `cache_reused` 标出来源。同一输出目录只允许一个运行持锁。更改输入或参数时改用新输出目录。

若某个受体已有与当前配体匹配的软锚，在该状态中加入 `"search_anchor": "state0-anchor.txt"`。路径相对于配置文件，锚坐标与该状态的受体及搜索盒同坐标系。加锚的状态显式采用 `--pose_selection late`，返回 Vina 原生精修后的首位分。无锚状态沿用引擎默认选姿。若要让所有亲和力分支都显式采用 Late，可在配置顶层加 `"affinity_pose_selection": "late"`。独立静态和静态重复沿用引擎默认选姿及各自预算。已解析配置记录锚路径和 SHA-256，对应搜索收据也记录锚摘要和实际选项。 [软锚输入与参数](ANCHOR_AND_MICROSTATE_RESEARCH.md)

每种子先从各状态 PDBQT 读取首位原生分 $S_s$。`population` 使用 $-RT\ln\sum_s p_s e^{-S_s/(RT)}$，`arithmetic` 使用占比加权算术平均，`equal` 使用等先验的软最小，`mean_unweighted` 使用等权算术平均，`minimum` 取最低分。每个方法再对主种子等权平均。`state_fractions` 按配置顺序给出归一化指数权重。可选的 `sensitivity_populations` 使用同一批姿势重算占比软最小，每组须与状态数相同，允许其中部分状态的占比为零。

使用 `--mode affinity` 或 `--mode both` 时，可加 `--cross-seed-affinity` 检查两组搜索的状态权重对同组分数的依赖。配置须恰有两个状态和两个主种子，两组各自的实际搜索种子集合须互不重叠。程序用每组分数计算等先验权重，再将该组权重用于另一组分数，加回相对于等先验的熵项，再对两个方向等权平均。四个单态分齐全时才输出 `cross_seed_equal`，单位为 kcal/mol。姿势及原生评分按所选主模式读出。

### 按搜索复现性缩小两态分差

用 `--mode affinity --state-contrast-weight W` 或 `--mode both --state-contrast-weight W` 添加一列评分。配置须恰有两个状态和两个主种子。两个主种子组的实际种子集合须互不重叠，同一组内两状态可以共用种子。输入权重范围为 0 到 1。

先跨种子求每个状态的平均分，再把两态分差乘以 `W`，保持两态算术均值，最后计算等先验软最小。设原四分算术均值为 $\mu$，两态平均分之差为 $d$，输出为 $\mu-RT\log\cosh(Wd/(2RT))$。使用 0 得到不加权的四分算术均值，使用 1 得到两态平均分的等先验软最小。该选项使用原来四次搜索的首位分，权重写入 `resolved_config.json`，温度和每组两态原分分别在已解析配置和 `scores.json` 的 `by_seed` 查看。

用 Python 函数 `fit_state_contrast_weight(first_group_scores, second_group_scores)` 可从一组独立校准配体的两组原分估计权重。两个输入按同一配体顺序排列，每行是同一顺序的两态分数。函数仅使用原分。拟合同一化学系列中的留出分差时，两端应使用从排除两块化学结构后得到的同一权重。校准与评分采用相同搜索深度、配体准备和种子设计。OGA 和 METTL3 的开发验证中，该组合未改善算术平均的分差精度。

短轨迹占比和 Vina 经验分产生的数值用于对照同测定活性差。解释成标准结合自由能需要平衡游离受体占比及同一标准态下的条件自由能。报告 IC50 时保留其测定终点。

### 复用同测定参考分子

先用 `--mode affinity` 搜索同一测定的参考分子。然后给每个查询分子使用同一份参考输出目录。受体文件、盒、每态搜索深度、选姿、引擎和种子都要匹配。工具按主种子和状态配对，核对实际搜索种子与原生收据。下面的例子用两个状态、两个主种子，整批复用参考的四次搜索。

```bash
python3 tools/score_receptor_ensemble.py reference.json --vina "$VINA" \
  --revision "$VINA_REVISION" --mode affinity --out "$REFERENCE"
python3 tools/score_receptor_ensemble.py query.json --vina "$VINA" \
  --revision "$VINA_REVISION" --mode affinity --out "$RESULT" --reference-run "$REFERENCE" \
  --reference-bound-state-prior 0.5 0.5 --reference-activity-nm 3.5
```

每个种子先在同一状态相减 $d_s=S_{\mathrm{query},s}-S_{\mathrm{ref},s}$，再用参考结合态的占比 $q_s$ 做软最小 $-RT\ln\sum_s q_s\exp(-d_s/(RT))$，最后对种子求平均。省略 `--reference-bound-state-prior` 时使用等权。权重按配置状态顺序提供，总和为 1。省略 `--reference-activity-nm` 时只输出与参考相比的分差。已知同测定效价时，加入 $RT\ln(a_{\mathrm{ref}}/1\,\mathrm M)$ 得到该测定标尺上的校准分，原生分仍从 `scores_kcal_mol` 读取。用 IC50 校准时，输出沿用 IC50 测定标尺。

查询各评分方法的轨数和时间在 `cost_by_arm` 中，实际查询消耗见 `physical_cost`。参考搜索的原始费用单列在 `same_assay_reference.reused_cost`，每个查询分子的运行无需再次支付这笔搜索费用。参考只适用于同测定且受体构象具有可比性的分子。Xu 2026 人 sEH 的 TPPU 校准在哌啶 T4 子系列将单体 MAE 从 1.770 降至 0.965 kcal/mol。四表合计 44 个分子的单体 MAE 从 1.126 升到 1.859。 [Xu 等](https://doi.org/10.1016/j.ejmech.2026.118773)

### 已知互斥辅酶的占位代价

如果实验已确认配体只结合无辅酶受体，可以给静态分加上辅酶占位代价。使用无辅酶的 `static_receptor`，在 JSON 顶层加入以下字段。示例对应 500 μM NADH 和 12 μM NADH Kd。

```json
"exclusive_cofactor": {
  "concentration_M": 0.0005,
  "kd_M": 0.000012
}
```

两个值都用 mol/L。浓度可以为零，Kd 必须大于零。用独立测得的辅酶 Kd，以及与其对应的游离辅酶浓度和温度。程序按 `temperature_K` 计算 `RT × log1p(concentration_M / kd_M)`，在 `scores.json` 输出 `exclusive_cofactor_penalty_kcal_mol`，并在逐种子和平均分中将加和结果记为 `cofactor_adjusted_native`。已有原分时，可用 Python 函数 `exclusive_cofactor_penalty(concentration_M, kd_M, temperature_K)` 只计算代价。配置省略该字段时只输出原有分数。该代价用于 `--mode static` 或 `--mode both` 的独立静态臂，复用原生分和姿势，无额外搜索。

这项计算描述同一配体在无辅酶和有辅酶下的条件差。输入需由独立证据确认互斥，并使用无辅酶的受体分，才能避免重复计算辅酶。相同浓度和辅酶 Kd 给出同一个常数，互斥配体之间的排名相同。

人 LDHA 的竞争配体 GSK2837808A 加 500 μM NADH 后，SPR 测得的差值为 +2.101 kcal/mol。同一研究的 NADH Kd 为 6.3 至 12 μM，对应占位代价 +2.224 至 +2.599 kcal/mol。干态 5W8K 原始分为 −8.838，校正后为 −6.614 至 −6.239，较实际 +NADH Kd 换算的 −9.862 kcal/mol 偏差更大。[Rai 等](https://doi.org/10.1021/acs.jmedchem.7b00941) · [补充方法 S7–S8](https://doi.org/10.1021/acs.jmedchem.7b00941.s001)

### 输出和成本

`scores.json` 保留每个搜索的轨数、原生分、姿势、收据与分组 CPU 时间。`resolved_config.json` 保留实际命令参数，`input_identity.json` 和收据记录引擎和输入摘要。每个分组报告搜索墙钟之和，整个批次另有实际经过时间。两态默认 `--mode both` 每种子 32 轨，加 `--static-repeat` 后为 48 轨。四态各 4 轨时，`--mode affinity` 每种子用 16 轨，`--mode both` 的独立静态臂另用 16 轨。建系与 MD 另计，可在 `receptor_preparation` 记录成本。首次运行须使用新目录，原始姿势和日志在 `data/jobs/`。任一搜索失败时退出非零，仍保留可计算的分数和静态姿势。多状态聚合要求该种子的所有状态成功，总平均要求每个主种子都有该方法的有效分数。
