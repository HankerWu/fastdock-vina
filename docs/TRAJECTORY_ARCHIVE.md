# Monte Carlo 轨迹存档

在直接提供刚性受体和单个配体的普通 Vina 对接中，加 `--pose_selection late --trajectory_archive accepted`
可将 Monte Carlo 接受的部分姿势纳入原生显式受体精修。`support` 对同一最终候选池按轨迹支持度重新排序，
`diverse` 在存档与末端名额分配时考虑坐标距离。
省略 `--trajectory_archive` 时采用原来的 Late 路径。存档模式使用原生优化器和评分权重，支持普通闭合环，
拒绝配体的虚拟原子、宏环闭合原子类型及与模板、极性几何、宽高斯缩放或 Armijo 组合。

```bash
./build/refine-pool/vina --receptor examples/basic/1iep_receptor.pdbqt \
  --ligand examples/basic/1iep_ligand.pdbqt --config examples/basic/1iep_receptor.box.txt \
  --pose_selection late --trajectory_archive accepted --refine_candidates 18 \
  --exhaustiveness 6 --max_evals 1100 --num_modes 6 --cpu 1 --seed 5 \
  --out 1iep_archive_accepted.pdbqt
```

每条独立随机轨迹额外保存最多 `--num_modes` 个已接受的姿势，取其初次局部优化后的能量、构象与化学重原子坐标。
采样节点位于原有第二次优化前，沿用同一随机序列和原搜索评分次数。存档用固定原子序号计算重原子 RMSD，
在低于 `--min_rmsd` 或坐标完全重合时保留较低能量。存档与历史轨迹的原有候选汇合后进入 Late 预评估，
完全相同的构象优先采用历史候选。末端精修上限可用 `--refine_candidates` 调整。 [Late 参数](../README.md#延后筛选候选姿势)

- `accepted` 按完整精度的最终 Vina 分数排序，同分时沿用 Late 精修筛选顺序。
- `diverse` 的每轨存档先排除比本轨已接受最佳软网格目标高出 3 个评分能量单位的姿势。存档超出
  `--num_modes` 时，找出固定原子对应的重原子 RMSD 最小的一对，删去该对中能量较高的姿势。
  Late 对合并池计算显式受体分子间能与配体内能之和，去重后将向上取整的一半精修名额留给得分最低的候选。
  每个其余名额优先从距离显式最佳分至多 3 个评分能量单位的候选中，选取到已选集合最近距离最大的姿势。
  窗口内候选用完后按显式分填补余量。这两个窗口都在扭转校正和共同内能参照之前应用，分别使用搜索
  软网格目标和固定坐标显式目标。精修后按完整精度的原生 Vina 分数排序。
- `diverse_trajectory` 只在逐轨迹存档中采用上述多样性规则，合并后按显式能量分配精修名额。
- `diverse_refinement` 沿用 `accepted` 的逐轨迹存档，只在合并后分配精修名额时加入多样性规则。
- `support` 为每个姿势统计支持它的独立轨迹数。某轨迹可用它保存的任何一个历史或存档姿势投一票，
  位移按同一重原子序号计算，在共同受体坐标系中的 RMSD 必须小于或等于 2.0 Å。
  落在池内最佳原生分加 1.0 kcal/mol 以内的所有姿势按票数降序排列，同票保持原生名次。
  其余姿势随后按原生名次排列。

各模式的 `--energy_range` 均基于池内最佳原生 Vina 分数。比较 `accepted` 和 `support` 的排序时，
可直接用 `support` 输出中的原生名次恢复 `accepted` 的排序。

以下命令在同一输入和种子上比较两种存档方式。两臂的末端精修输入上限均为 18。

```bash
for archive in accepted diverse; do
  ./build/vina --receptor examples/basic/1iep_receptor.pdbqt \
    --ligand examples/basic/1iep_ligand.pdbqt --config examples/basic/1iep_receptor.box.txt \
    --pose_selection late --trajectory_archive "$archive" --refine_candidates 18 \
    --exhaustiveness 6 --max_evals 1100 --num_modes 6 --cpu 1 --seed 5 --search_counters \
    --out "1iep_archive_${archive}.pdbqt"
done
```

每个 PDBQT 模型开头包含以下字段。浮点数使用可往返恢复的精度。

```text
REMARK VINA ARCHIVE RESULT: <native_score> <rmsd_lb> <rmsd_ub>
REMARK VINA NATIVE: <native_score> <native_rank>
REMARK VINA ARCHIVE SUPPORT: <votes> <eligible:0|1> <computed:0|1>
REMARK VINA ARCHIVE SOURCE: <historical|accepted>
REMARK VINA ARCHIVE MODE: <accepted|support|diverse|diverse_trajectory|diverse_refinement>
```

原生名次从 1 开始。来源是该模型进入显式精修时的候选来源。
`eligible` 表示是否落在原生 +1.0 kcal/mol 窗口。仅 `support` 计算票数并将 `computed` 写为 1。
其余模式的这两个计数字段均为 0，`eligible` 仍按同一个窗口填写。

常规日志同时报告 `Late pose selection` 和 `Trajectory archive`。
`native` 与 `extra` 分别统计各轨迹原有与额外存档的候选。 `extra_prescore` 和 `extra_refine` 分别
统计实际参加显式预评估和精修的存档来源候选。 `native_search_evals` 和 `native_search_refinements` 统计
原有 Monte Carlo 路径的评分评估和接受后第二次优化。 `retained` 是输出能量窗前的姿势数量。

```bash
python3 benchmarks/check_trajectory_archive.py build/refine-pool/vina /path/to/pre-archive/vina
```

数值回归的入口在 [check_trajectory_archive_numeric.cpp](../benchmarks/check_trajectory_archive_numeric.cpp)。
