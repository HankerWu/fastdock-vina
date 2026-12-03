# 图表与复现

[English](FIGURES.en.md)

## 加速比图

![100 个靶点的配对墙钟时间与加速比](figures/speedup-summary.png)

种子 43 的独立复验比较官方 AutoDock Vina 1.2.7 与当前默认 FastDock，在 100 个不同的人源蛋白上分别运行四线程、八条轨迹和完整 Vina 搜索。左图每个点对应同一靶点的一对墙钟时间，横轴是官方 Vina，纵轴是 FastDock。两轴使用相同对数刻度，虚线表示耗时相等。右图按靶点加速比排序，加速比为官方 Vina 的墙钟时间除以 FastDock 的墙钟时间。实线是按靶点等权的几何平均 2.336×，阴影是 95% 配对 bootstrap 区间 2.273–2.404×。 [逐靶数据](../benchmarks/target100/results.csv) · [计时与区间算法](TARGET100.md) · [SVG](figures/speedup-summary.svg)

## 对接构象图

![1IEP 对接构象叠加](figures/docking-overlay.png)

官方 AutoDock Vina 1.2.7 和当前默认 FastDock 用仓库的 1IEP 受体、配体和搜索盒各自执行完整搜索。两次运行使用 Vina 评分、种子 43、四线程、`exhaustiveness=8`、`max_evals=0` 和 `num_modes=3`。两份 PDBQT 逐字节一致，三个构象的评分依次为 −13.198、−11.217 和 −11.065 kcal/mol。 [运行参数、坐标和文件哈希](../benchmarks/docking-figure.json) · [保存的 PDBQT](../examples/basic/1iep_docked.pdbqt)

图中展示排名第一的构象。A 显示受体全貌，B 放大配体所在口袋。灰色点和线分别表示受体重原子和 Cα 骨架轨迹，蓝色粗线和橙色细线分别对应官方 Vina 和 FastDock。配体在受体坐标系中直接叠加，图中显示 37 个重原子。按 PDBQT 的 0.001 Å 输出精度比较时，所有 40 个原子的 RMSD 为 0.000 Å。配体键由原始 SDF 拓扑和原子映射确定。 [拓扑与映射](../examples/basic/1iep_topology.json) · [SVG](figures/docking-overlay.svg)

## 重新生成

复现图表需要 Python 3.10+。从仓库根目录运行绘图脚本。

```bash
python3 -m pip install numpy matplotlib
python3 tools/plot_speedup.py --results-csv benchmarks/target100/results.csv
python3 tools/plot_docking.py
```

两条命令均生成 PNG 和 SVG，默认写入 `docs/figures/`。用 `--output-dir` 可以指定其他输出目录。 [加速比绘图脚本](../tools/plot_speedup.py) · [构象绘图脚本](../tools/plot_docking.py)
