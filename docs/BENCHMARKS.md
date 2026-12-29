# 基准与验证

[English](BENCHMARKS.en.md) · [Vina 百靶对照](TARGET100.md) · [AD4 地图对照](AD4.md)

## 性能怎么量

比较版本时，记录两边的源码提交、构建方式和运行参数。使用相同的受体、配体、搜索盒或输入地图，以及相同的评分参数、种子、线程数、搜索轨迹数和求值预算。固定可用 CPU，在同一台机器上交替运行版本并重复测量，降低运行顺序和系统负载对结果的影响。

- CLI 的端到端墙钟时间从进程启动计到结束，包含读入、建表或建图、搜索、精修和写出。若测量排除了某一步，单独注明计时范围。进程 CPU 时间和峰值 RSS 分别报告。
- 明确区分完整搜索和限次搜索。`--max_evals 0` 表示不另设求值上限，仍使用引擎的搜索步数。正值为每条 Monte Carlo 轨迹的求值限制，在轨迹内的外层搜索步之间检查。`--exhaustiveness` 决定轨迹数，`--cpu` 控制可用线程数。
- 加速比为基线耗时除以候选耗时，大于 1 表示候选更快。说明比值来自每对测量还是两版各自的中位数。跨用例汇总时，等权几何平均计算的是各用例加速比，延迟总和与它回答不同的问题。保留逐次数据和输出核对结果。

两个基准的编译条件、输入来源和逐项结果见各自报告。[源码与数据来源](PROVENANCE.md)

## 数值怎么核对

在两版以相同模式和参数运行后，先检查是否成功生成结果，再比较每个模式的排名、能量和坐标。文件逐字节一致覆盖输出文本及其舍入精度。需要核对引擎的双精度结果时，比较 C++ 接口的十六进制浮点输出，并记录多配体坐标来自 API 还是 PDBQT。将测试覆盖的输入、平台和模式与结论一起报告。 [数值行为与适用条件](IMPLEMENTATION.md#数值行为)

### 命令行回归

在仓库根目录构建时加上 `--with-split`，即可用下列回归检查批处理、输出路径冲突和 PDBQT 拆分。 [编译说明](../README.md#编译)

```bash
python3 benchmarks/check_pro_scoring.py build/vina
python3 benchmarks/check_batch_inputs.py build/vina
python3 benchmarks/check_map_output_paths.py build/vina
python3 benchmarks/check_split_output.py build/vina_split
```

安装 RDKit 后，运行 `python3 benchmarks/check_pro_scoring.py build/vina --prepare` 可额外验证完整模型、首姿复分和批量顺序不变性。与上游 Vina 逐字节对照时，显式使用 `--scoring vina`。

### C++ 精度对照

将同一个 `check_upstream_parity.cpp` 分别与 FastDock 和官方库对象链接。FastDock 默认将对象保存在 `build/obj/`。在 GNU/Linux x86-64 上用 GCC 构建时，链接这些 Vina 对象的驱动应使用相同 GCC 和匹配的 LTO 参数，默认四个编译任务对应 `-flto=4`。对每个版本使用其 `src/lib` 头文件及库对象，排除 `main.o` 和 `split.o`。各版使用与其库对象匹配的编译器、编译选项与 Boost 参数。测试驱动的 `search` 和 `grid` 使用四条轨迹及 `max_evals=12000`，`full` 使用八条轨迹和完整预算。`optimize_search` 在同一引擎上先做一步局部优化，再用一条轨迹和 `max_evals=12000` 搜索，可用于检查宏环精修是否读到了正确的闭环原子力。 [对照程序与参数](../benchmarks/check_upstream_parity.cpp) · [官方源码版本](PROVENANCE.md#版本标识)

在 Bash 中将 `FASTDOCK_PARITY` 和 `VINA_PARITY` 设为两份对照程序的路径。两份程序都应成功运行，生成的 1IEP 限次搜索输出应非空且完全一致。

```bash
args=(vina search 1 42 examples/basic/1iep_receptor.pdbqt ''
      examples/basic/1iep_ligand.pdbqt examples/basic/1iep_receptor.box.txt)
out=$(mktemp -d) &&
  "$FASTDOCK_PARITY" "${args[@]}" > "$out/fastdock.hex" &&
  "$VINA_PARITY" "${args[@]}" > "$out/vina.hex" &&
  test -s "$out/fastdock.hex" &&
  cmp "$out/fastdock.hex" "$out/vina.hex"
```

### 融合乘加构建

`grid_samples` 在同一张固定种子的合成地图上测试 10,000 个盒内和盒外坐标，每行输出两个能量值及三个梯度分量的十六进制浮点数。用 GCC 11.4 和 `-mfma` 运行完整驱动，无论是否开启 LTO，五列均逐位一致。对照时保持驱动源码、编译和链接选项相同。开启 LTO 后，同一份官方格点目标文件链接到只运行格点探针的驱动时，3,239 个位置的 x 或 y 梯度会出现末位变化。

在 Linux x86-64 上用 GCC 11.4、Boost 1.67 和 `-mfma` 对照官方 develop `bb64e5e`。两种 LTO 设置各运行 1IEP 的 Vina 单轨及八轨、Vinardo 单轨（种子 42），以及 1UW6 的 AD4 单轨（种子 43）。使用完整搜索预算，八对 PDBQT 均逐字节一致。另用 `-mfma -ffp-contract=off`、关闭 LTO 核对 1IEP 的 Vina 单轨和 1UW6 的 AD4 单轨，两对完整输出一致。[官方对照源码](https://github.com/forlilab/AutoDock-Vina/tree/bb64e5e26b520569a86360d69248069b5e665b3f)

含锌的 1S63 和含柔性残基的 1FPU 使用上游示例的 AD4 地图，各用单核、单轨、种子 42。开启与关闭 LTO 各跑完整搜索和 `--max_evals 12000`，八对 PDBQT 均逐字节一致。另以 `-mfma -ffp-contract=off` 且关闭 LTO 复查两组限次搜索，两对也逐字节一致。
