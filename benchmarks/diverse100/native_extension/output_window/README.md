# 只改变返回能窗时的原生对照

生产和原差分的两种搜索设置、12 个预先登记的类别哨兵、同一主种子构成 48 对。每对复用一个有哈希的原始端点，另一端只改发布能窗后实际重跑。96/96 个格均有姿势，48 个新增原生进程实耗 382.509 CPU 秒。全部 48 对的 3 kcal/mol 窄窗文件都是 100 kcal/mol 宽窗文件的字节级前缀；三阶段 E/G、Top‑1 和同 K 最佳姿势在 48/48 对中全部相同。19 对在宽窗下总共多发布 87 个模式，其中两对改善返回池 Oracle。

|引擎与搜索设置|宽窗增加模式的对数 / 12|增加模式总数|窄窗→宽窗 Oracle 均值（Å）|两窗相同的 Top‑1（Å）|
|---|---:|---:|---:|---:|
|生产，低名义|10|37|5.720→5.697|6.368|
|生产，原生默认|2|15|2.970→2.970|4.955|
|原差分，低名义|5|23|4.492→4.363|5.739|
|原差分，原生默认|2|12|2.929→2.929|4.815|

两个能窗都固定在 100 时，原差分原生默认相对低名义的首姿仍改善 0.925 Å，生产改善 1.414 Å。在这些哨兵上的首姿收益无法由返回能窗解释。仍待拆开的是搜索穷尽度、调用限额及搜索期间保留等过程。既有 100 靶首种子全量原差分结果和这 12 项有不同分母。逐对的宽窄键、工作量匹配、共同 K 及连续误差都在原表里。[事前方案](PROTOCOL.md) · [48 对原始比较](results/pairs.csv) · [96 格的计时、内存与三阶段计数](results/cells.csv) · [所有模式](results/ranks.csv)

从仓库根目录运行。DATA 指向经 restore_panel.py 恢复的输入，BINS 指向 engine_lock.csv 对应的二进制注册表。即使只回放，程序也核验 ELF 和该配置启用的参数。

~~~sh
D=benchmarks/diverse100
W=$D/native_extension/output_window
python "$D/archive_runs.py" restore /tmp/window-base "$D/structural/raw/nominal"
python "$D/archive_runs.py" restore /tmp/window-base "$D/structural/raw/native"
python "$D/archive_runs.py" restore /tmp/window-interventions "$W/raw"
python "$W/experiment.py" --nominal /tmp/window-base --native /tmp/window-base --data "$DATA" --bins "$BINS" --out /tmp/window-interventions --results /tmp/window-report
diff -r "$W/results" /tmp/window-report
~~~

在空的 --out 路径下增加 --execute 会原生计算 48 个干预格。原收据和干预收据的运行协议、参数、输入、源码、二进制及输出都经过单独核验。每个新增格的完整 PDBQT、日志、主机记录与峰值内存均在 raw/。
