# FastDock Vina

[English](README.en.md) · [百靶基准](docs/TARGET100.md) · [AD4 地图基准](docs/AD4.md) · [实现说明](docs/IMPLEMENTATION.md)

FastDock 是 AutoDock Vina 的 CPU 优化分支，支持 Vina、Vinardo 和 AutoDock4（AD4）评分。在 100 个不同的人源蛋白上，默认 FastDock 相对官方 Vina 1.2.7 的端到端**几何平均加速比为 2.336×**（95% 配对 bootstrap 区间 2.273–2.404）。100 个靶点上 FastDock 都更快，两版写出的 100 对完整 PDBQT 构象文件逐字节一致。

| 100 个靶点，Vina 评分 | 官方 Vina 1.2.7 | FastDock |
| --- | ---: | ---: |
| 各靶运行耗时之和 | 1,315.32 s | 542.70 s |
| 进程累计 CPU 时间之和 | 4,542.63 s | 2,076.28 s |
| 单次进程峰值内存（RSS）中位数 | 487.37 MiB | 24.24 MiB |

每个靶点用同一受体、配体和搜索盒，在同一组四个 CPU 核上，用种子 43 跑八条搜索轨迹。计时包含读入、建图、搜索、精修和写出。每个靶点各占相同权重，因此上面的总耗时之比与几何平均加速比不同。测试衡量运行成本和输出一致性，结合亲和力与实验构象精度需要单独评估。[逐靶原始数值](benchmarks/target100/results.csv) · [输入来源、统计方法与复跑](docs/TARGET100.md)

![100 个靶点上两版的端到端耗时和逐靶加速比](docs/figures/speedup-summary.png)

AD4 评分在六套既有地图上另测两个种子，12 组配对的几何平均加速比为 **2.867×**，12 对完整构象文件均逐字节一致。[AD4 逐例结果与参数](docs/AD4.md)

## FastDock 如何加速

- **只为会用到的原子对建表。** Vina 按原子类型和距离查询相互作用能，许多原子对可共享同一张表。FastDock 根据实际受体和配体选择表项，普通相互作用只存到评分截断距离，大环闭合项保留自己的范围。同一受体的批处理可复用已有评分表、网格和受体空间索引。[评分表](src/lib/precalculate.h) · [受体与地图](src/lib/cache.cpp)
- **按空间邻近关系建图。** 相邻格点面对的大多是同一批受体原子。FastDock 找出在截断距离内的行段，复用两个坐标轴上的距离，按层并行写入较大的网格。每个格点仍按原来的原子顺序累加。搜索时，三线性插值从一个基址按步长读取同一立方体的八个角点。[建图](src/lib/cache.cpp) · [插值](src/lib/grid.cpp)
- **减少局部优化中的矩阵访存和无用求力。** BFGS 用逆 Hessian 矩阵估计搜索方向。按列连续存放矩阵后，编译器可用 SIMD 指令同时更新多个分量，各分量保留原累加次序。回溯线搜索要求试步能量下降到 Armijo 阈值以下。如果保守能量下界已经达到或超过拒绝阈值，就能提前结束该试步。有些中间试步只需求能量，留用时才补算原子力。每次尝试照常计入预算，末次试步保留真实能量。[BFGS 与线搜索](src/lib/bfgs.h) · [数值行为](docs/IMPLEMENTATION.md#数值行为)
- **让轨迹共用只读数据。** 工作线程共享受体、原子拓扑和配对列表，独立维护坐标与力，并在下一条轨迹复用缓冲区。扭转树的子片段可直接使用父片段已变换的转轴端点。筛选构象时，已累加的平方距离一旦足以排除最近邻，就可以结束这一次 RMSD 比较。轨迹种子与结果归并仍按轨迹编号处理。[轨迹调度](src/lib/parallel_mc.cpp) · [扭转树](src/lib/tree.h) · [构象比较](src/lib/coords.cpp)
- **利用 AD4 的电荷与几何信息。** AD4 按原子类型和电荷共享配对表，用扭转树给出的最大可达距离缩短配体内配对表，超过短表时使用原评分公式。电势图和去溶剂化图共用晶格时，同一顶点的两种值相邻存储，可以一起读取。[AD4 地图](src/lib/ad4cache.cpp) · [现成地图上的实测结果](docs/AD4.md)

在同一轮百靶测试中，关闭链接时优化（LTO）的 FastDock 相对官方 Vina 1.2.7 已有 **2.237×** 的墙钟加速。默认 Linux x86-64 GCC 构建开启 LTO，让编译器跨源文件优化调用。同一份引擎代码由此再快 **1.044×**，两项相乘就是 **2.336×**。三个构建在每个靶点写出的完整 PDBQT 都逐字节一致。[关闭 LTO 的逐靶计时](benchmarks/target100/lto-control.csv) · [官方版和默认版的逐靶计时](benchmarks/target100/results.csv)

## 编译

需要 Python 3.8+、支持 C++14 的 GCC 或 Clang，以及 Boost 的开发头文件和库。Ubuntu / Debian 可运行

```bash
git clone https://github.com/HankerWu/fastdock-vina.git
cd fastdock-vina
sudo apt-get install build-essential python3 libboost-all-dev
python3 tools/build.py --jobs 4
```

macOS 安装 Xcode Command Line Tools 后可使用 Homebrew 提供的 Boost。

```bash
brew install boost
python3 tools/build.py --boost-prefix "$(brew --prefix boost)" --jobs 4
```

默认生成 `build/vina`。加 `--with-split` 可同时构建 `vina_split`。默认保留 `build/obj` 供 C++ 回归链接，`--binary-only` 可在新的输出目录中仅保留可执行文件。GCC 的 LTO 并行数沿用 `--jobs`。Clang、非 Linux x86-64 平台和 `vina_split` 使用普通发布参数。[构建入口](tools/build.py)

## 运行 1IEP 示例

```bash
mkdir -p demo_out
./build/vina \
  --receptor examples/basic/1iep_receptor.pdbqt \
  --ligand examples/basic/1iep_ligand.pdbqt \
  --config examples/basic/1iep_receptor.box.txt \
  --scoring vina --cpu 4 --seed 43 \
  --exhaustiveness 8 --max_evals 0 --num_modes 3 \
  --out demo_out/1iep_out.pdbqt
```

图中叠加的是两版独立运行得到的第一名构象。两者对伊马替尼的最佳评分均为 **−13.198 kcal/mol**，三种输出构象的完整文件一致。[示例输出](examples/basic/1iep_docked.pdbqt) · [图注与复现](docs/FIGURES.md)

![官方 Vina 与 FastDock 在 1IEP 上所得的伊马替尼构象叠加](docs/figures/docking-overlay.png)

## 常用接口

| 用途 | 用法 |
| --- | --- |
| 固定构象评分 | `--score_only` 打印能量分项。对单个直接读入的配体和受体，省略全部六项搜索盒参数会自动建盒。 |
| 局部优化 | `--local_only` 在网格上优化输入构象，再进行评分。单配体可显式使用 `--autobox`。 |
| 全局搜索 | 默认执行蒙特卡洛搜索。Vina/Vinardo 直接读取受体时默认做显式受体精修。`--exhaustiveness` 控制轨迹数，`--cpu` 控制线程数。 |
| 多个配体 | `--ligand FILE...` 做同时对接。`--batch FILE... --dir DIR` 分别处理每个配体，输出目录须已存在。 |
| 地图 | Vina/Vinardo 使用 `--receptor` 建图或用 `--maps PREFIX` 读图。AD4 使用 `--maps`，需要电势和去溶剂化图层，可附加柔性残基 `--flex`。 |
| 截断距离 | Vina/Vinardo 直接读取受体时，可用 `--interaction_cutoff` 指定 (0, 20] Å 的普通相互作用截断距离，默认 8 Å。读写地图使用默认截断。 |

完整参数见 `build/vina --help` 与 `--help_advanced`。批处理、地图读写、精修和 C++ 接口的行为见[接口与实现](docs/IMPLEMENTATION.md)。

## 许可与引用

FastDock 按 Apache License 2.0 发布，保留 AutoDock Vina 的版权与署名。研究中使用时请引用 Trott 与 Olson 的 Vina 原始论文（2010），以及 Eberhardt 等人的 Vina 1.2.0 论文（2021）。[许可证](LICENSE) · [源码与数据来源](docs/PROVENANCE.md) · [Vina 原始论文](https://doi.org/10.1002/jcc.21334) · [Vina 1.2.0 论文](https://doi.org/10.1021/acs.jcim.1c00203)
