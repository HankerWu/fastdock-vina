# 固定姿势与配体化学拓扑

Vina 从准备 PDBQT 的坐标和可动矩阵推断键，随后生成 XS 类型和内部评分配对。直接加载保存姿势时会重新执行推断。为了在已准备配体的拓扑上评价另一个姿势，可在同一配体上只替换实验坐标或保存坐标。

```bash
./build/vina --receptor receptor.pdbqt --config box.txt \
  --ligand prepared.pdbqt --pose_coordinates model.pdbqt --scoring vina \
  --score_only --unbound_energy 0
```

`--pose_coordinates` 接受一个或多个文件。每个文件为裸配体 PDBQT 或只包裹一个完整 `MODEL … ENDMDL` 的 PDBQT。每份文件与准备配体的非坐标 atom 识别字段、显式电荷和类型、分支结构、`TORSDOF` 及 Meeko 化学映射备注应一致。坐标须有限，原子 serial 须为唯一的正整数。旧评分备注可保留在姿势中。该选项限单配体、显式刚性受体的 Vina 或 Vinardo 固定评分。可使用相应构建本来支持的 Vina `--net_polar` 分项或普通评分。普通评分的 `--unbound_energy 0` 便于保存相同参照尺度。准备图推断有误时，坐标移植仍沿用该准备图。

多姿势复分时，在同一条命令中写 `--pose_coordinates first.pdbqt second.pdbqt`。普通固定评分需用配置文件或命令行给定同一搜索盒的中心和尺寸。普通固定评分和 `--net_polar` 支持多文件模式，`--polar_burial` 仍只接受单个姿势。`--net_polar` 会在一个进程中顺序复用受体、准备配体拓扑、极性位点及 XS 原子对势表，按各姿势坐标重建空间索引，并按输入顺序输出每个姿势的完整诊断组。普通评分未指定 `--unbound_energy` 时对每个姿势单独计算参照值。后续输入出错时，已经完成的行可能写入标准输出。调用方应先确认退出码为零，再核对输出组数与输入文件数相等。

## 使用已核实的配体键

```bash
./build/vina --receptor receptor.pdbqt --config box.txt \
  --ligand prepared.pdbqt --ligand_bonds ligand.bonds --scoring vina \
  --cpu 1 --seed 42 --out poses.pdbqt
```

`--ligand_bonds` 使用每行两个以空白分隔的正整数 PDBQT atom serial。每条化学键只列一次，端点顺序任意。允许空行和 `#` 注释。表须包含当前单个 PDBQT 配体所有实际原子之间的化学键，包括 PDBQT 显式氢原子的共价键。应从经核验的制备化学图和 atom serial 映射派生，省略没有写入 PDBQT 的隐式氢。引擎核对 serial、重复、连通性、端点坐标、显式氢的邻接数、原有 BRANCH 边及可动矩阵。表作为化学连接的来源。提供方负责保证同一刚性片段内的化学边完整，尤其是环闭合边。

该路径可用于 Vina 或 Vinardo 的单配体、刚性受体搜索、局部精修及固定评分，并可和 `--pose_coordinates` 配合。引擎沿用匹配的原 PDBQT 扭转树，用明确邻接生成 XS 类型和内部评分配对。宏环虚拟点和水探针、柔性受体以及预计算地图超出此路径。默认 CLI 沿用原来的几何键推断。受体沿用既有推断。

### 不同配体的批量局部精修

同一个刚性受体、同一显式搜索盒内，使用 Vina 的 `--local_only` 时，`armijo` 和 `geometry` 也支持不同配体的 `--batch`。不要为不同配体提供一份共享键表。每个配体独立推断键、重置优化器并取得自己的 `--max_evals` 预算。几何预条件模式用笛卡尔位移调整优化步长。`rigid_metric` 仍只支持单配体。先准备输出目录。

```bash
build/vina --receptor receptor.pdbqt --config box.txt --cpu 1 --seed 21341 \
  --local_only --refinement_optimizer geometry --max_evals 250 \
  --dir results --batch ligand1.pdbqt ligand2.pdbqt
```

解析失败沿用普通批量模式的跳过和报告规则。检查逐输入输出文件及成功条数。两种可选优化器都会为成功的配体依次打印 `Local refinement`。默认优化器不变。

### 同一键表的批量局部精修

对同一个配体的多份起始坐标，显式给定受体、搜索盒和已有输出目录。每个输入是一个不带 MODEL 包裹的单配体 PDBQT。所有输入必须共用同一套原子编号和化学连接，调用方负责确认这份键表适用于每份文件。引擎对每份输入按单配体规则解析并检查键表，复用受体和搜索盒。

```bash
build/vina --receptor receptor.pdbqt --config box.txt --cpu 1 \
  --local_only --ligand_bonds ligand.bonds --dir results --batch start1.pdbqt start2.pdbqt
```

使用 Vina 时，可以在上述命令中加 `--refinement_optimizer armijo` 或 `--refinement_optimizer geometry`。例如，`--max_evals 32` 让每个起始姿势最多调用 32 次梯度，包含盒恢复重试。0 沿用原迭代限制。这两种模式按输入顺序各打印一行 `Local refinement`，列出实际调用数和最终优化目标。`rigid_metric` 仍限单姿，Vinardo 批量局优沿用默认优化器。

输出沿用批量命名规则。请读各姿势文件，批量局优不逐项打印单配体能量明细。显式键表批次在首个失败处以非零状态退出，前面写出的文件可能保留。该组合限 Vina 或 Vinardo 的显式刚性受体局部精修，不能和自动盒、预计算地图、no_refine、全局搜索、固定打分或随机化组合使用。
