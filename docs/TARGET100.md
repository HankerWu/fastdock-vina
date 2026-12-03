# FastDock 百靶 CPU 对接基准

[English](TARGET100.en.md)

以官方 AutoDock Vina 1.2.7 为基线，默认 FastDock 在 100 个人源蛋白上的墙钟时间加速比为 **2.336×**（95% 区间 2.273–2.404）。100 个靶点均更快，100 对输出 PDBQT 均逐字节相同。逐靶观察到的加速比为 1.816–3.364×。 [逐靶原始数据](../benchmarks/target100/results.csv)

![百靶同输入的墙钟时间与逐靶加速比](figures/speedup-summary.png)

| 指标 | 官方 AutoDock Vina 1.2.7 | FastDock |
| --- | ---: | ---: |
| 成功完成的靶点 | 100/100 | 100/100 |
| 100 次进程墙钟之和 | 1,315.32 秒 | 542.70 秒 |
| 100 次进程 CPU 时间之和 | 4,542.63 秒 | 2,076.28 秒 |
| 各进程峰值 RSS 中位数 | 487.37 MiB | 24.24 MiB |
| 跨靶平均最佳分数 | −9.755 kcal/mol | −9.755 kcal/mol |

CPU 加速比的几何平均为 2.050×。每靶保存 1–3 个输出模式，89 靶保存三种，7 靶保存两种，4 靶保存一种。CSV 保留各模式的 kcal/mol 分数和完整输出的 SHA-256。PDBQT 一致性以 CLI 输出精度为准。

墙钟加速比为每靶官方耗时除以同靶 FastDock 耗时，再对 100 个比值取等权几何平均。95% 区间以靶点为抽样单位，在固定随机种子 240317 下有放回抽样 10,000 次，每次取 100 个配对比值的对数均值，最后对第 2.5 和第 97.5 百分位取指数。表中墙钟为各进程耗时相加，同批任务并行执行。 [统计脚本](../tools/summarize_target_benchmark.py)

## 构建与测量条件

| 版本 | 源码提交 | 受测二进制 SHA-256 |
| --- | --- | --- |
| 官方 AutoDock Vina 1.2.7 | `8eb40404f4f45608acb3b01427587ac049f27c1f` | `eef47f027fc9cbd55178f01fab61c7cfddc2f0ed7792919253a972da0a3aa94b` |
| FastDock，含链接时优化（LTO） | `e9ba9495788d5ce85d97c0126e0927c81f494646` | `f083b372c299952041b8d806eb7cb2a63b602c30445424a5815a18f4a987c406` |

同一台共享主机使用 Intel Xeon Platinum 8362（x86-64）、Ubuntu 22.04.5 LTS、Linux 5.4.250、GCC 11.4.0 和静态 Boost 1.67。两个构建均使用 `-O3 -DNDEBUG -std=c++14 -pthread -fvisibility=hidden`，FastDock 另加 `-flto=4`。每个进程绑定四个物理核，五组核并行处理靶点。同靶两版使用同组核心，官方先跑和 FastDock 先跑各 50 靶。计时覆盖子进程启动、读入、建图、搜索及构象写出，输入文件复制与结果归档在计时窗外。CPU 时间为子进程用户态和系统态之和。

双方均使用 Vina 评分、种子 43、八条搜索轨迹（`--exhaustiveness 8`）、完整搜索预算（`--max_evals 0`）、最多三种输出模式，以及默认的 0.375 Å 格点间距和 3 kcal/mol 能量窗。此处比较的是通用 Vina 评分入口的端到端性能。 [官方发布标签](https://github.com/forlilab/AutoDock-Vina/releases/tag/v1.2.7) · [AD4 专项](AD4.md)

## 冻结输入和许可

每个靶点有一个受体、一个共晶配体和一个搜索盒。靶点按 UniProt accession 去重，使用 PDBe SIFTS 核对作者链与人源蛋白身份。研究先保留此前配对测试的十个公开共晶，再按 DUD-E 靶点短名和其他公开 PDB 候选的 accession 顺序补齐，从 105 个通过短搜索的蛋白中冻结前 100 个。选择时只检查来源、身份、坐标及 CLI 可运行性。 [输入清单及 SHA-256](../benchmarks/target100/panel.json) · [逐靶来源、作者链与 CCD 配体标识](../benchmarks/target100/targets.csv) · [PDBe SIFTS](https://www.ebi.ac.uk/pdbe/docs/sifts/)

- 73 例来自官方 DUD-E 的受体和共晶配体文件。制备使用 Open Babel 3.1.0 转为 PDBQT，搜索盒以晶体配体重原子包围盒为中心，各边两端各加 6 Å，最小边长 20 Å。公开准备脚本从 DUD-E 官方站下载原始文件。受体 PDBQT 的一行文件名注释可能因制备路径不同而变化，脚本在这行使用固定文件名，再按可移植版本的 SHA-256 校验完整受体，同时按原 SHA-256 校验配体和搜索盒。DUD-E 站点提供公开下载，未发现其预制文件的明确再分发许可。 [DUD-E 下载](https://dude.docking.org/targets/) · [DUD-E 论文](https://doi.org/10.1021/jm300687e)
- 27 例为本地已制备的公开 RCSB PDB 共晶。公开脚本从仓库内的制备输入归档恢复这些受体、配体和各自的搜索盒，逐文件核对原 SHA-256。wwPDB 将归档数据置于 CC0 1.0，逐靶来源表链接原始登记。 [制备输入归档](../benchmarks/target100/rcsb-inputs.tar.gz) · [wwPDB 使用政策](https://www.wwpdb.org/about/usage-policies)

## 复算与重跑

从仓库根目录复算公开结果及图表。绘图需要 Matplotlib。

```bash
python3 tools/summarize_target_benchmark.py
python3 tools/plot_speedup.py
```

完整重跑需要 Linux、Python 3.9+ 和 Open Babel 3.1.0。准备脚本默认从 PATH 调用 `obabel`，也可用 `--obabel` 指定程序。已有 DUD-E 下载文件时，传 `--dude-dir DIR` 可从 `DIR/<靶点名>/` 读取原始文件。先准备输入，再将环境变量 `FASTDOCK_BENCH_BOOST_PREFIX` 指向 Boost 1.67 的安装前缀，内含头文件和静态库。测量使用的 FastDock LTO 参数由 Linux x86-64 下的 GCC 构建入口自动启用。

```bash
python3 tools/prepare_target_inputs.py --output-dir build/target100-inputs

git clone --depth 1 --branch v1.2.7 https://github.com/forlilab/AutoDock-Vina.git build/target100-official-source
mkdir -p build/target100-official-source/tools
cp benchmarks/target100/engines/build-official.py build/target100-official-source/tools/
python3 build/target100-official-source/tools/build-official.py \
  --jobs 4 --boost-prefix "$FASTDOCK_BENCH_BOOST_PREFIX" --output-dir build/target100-official --binary-only
python3 tools/build.py \
  --jobs 4 --boost-prefix "$FASTDOCK_BENCH_BOOST_PREFIX" --output-dir build/target100-fastdock --binary-only
```

以下配置复用受测的五组 CPU 编号。如果本机拓扑不同，请填写本机可用的互不重叠的四核组。公开重跑只启动这两个版本，原复验所在批次还有其他候选，因此同靶的运行次序和竞争负载可能不同。

```bash
python3 - <<'PY'
import json
from pathlib import Path

out = Path("build/target100-replay")
out.mkdir(parents=True, exist_ok=True)
engines = [
    {"id": "official-v1-2-7", "binary": "../target100-official/vina"},
    {"id": "current-lto", "binary": "../target100-fastdock/vina"},
]
config = {
    "panel": "../target100-inputs/panel.json",
    "engines": "engines.json",
    "output": "results",
    "cores": [[0, 1, 2, 3], [4, 5, 6, 7], [16, 17, 18, 19],
              [32, 33, 34, 35], [48, 49, 50, 51]],
    "order_seed": 43043,
    "search": {"exhaustiveness": 8, "max_evals": 0, "num_modes": 3, "seed": 43},
}
(out / "engines.json").write_text(json.dumps(engines))
(out / "config.json").write_text(json.dumps(config))
PY

python3 tools/benchmark_targets.py build/target100-replay/config.json
python3 tools/summarize_target_benchmark.py --from-run build/target100-replay/results \
  --results-csv build/target100-replay/results.csv
```

续跑会核对冻结输入和二进制。已成功完成的靶点整组复用，中断的靶点与参照一起重跑，加 `--retry-failures` 可重跑对应的失败组。
