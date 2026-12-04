# 口袋侧链热涨落对固定姿势评分的影响

`torsions.py` 按受体初始结构生成侧链首个二面角 χ1 的平衡采样。`score_frames.cpp` 在这些受体坐标上对原生输出的每个配体姿势重新计算分子间作用。两个程序都用于离线实验。

## 输入与计算

从 FastDock 根目录构建。下面的 `BOOST` 是构建同一批引擎对象时所用的 Boost 前缀，示例采用静态库。

~~~bash
python tools/build.py --boost-prefix "$BOOST" --output-dir "$BUILD"
B=benchmarks/affinity_reference_ensemble/pocket_motion
objs=()
for f in "$BUILD"/obj/*.o
do
    case "${f##*/}" in main.o|split.o) continue ;; esac
    objs+=("$f")
done
c++ -O3 -DNDEBUG -std=c++14 -pthread -fvisibility=hidden -Isrc/lib -I"$BOOST/include" \
  "$B/score_frames.cpp" "${objs[@]}" \
  "$BOOST"/lib/libboost_{thread,filesystem,program_options,serialization,system}.a -o "$BUILD/score_frames"

python "$B/torsions.py" receptor.pdbqt sampling.json "$FRAMES" --center "$X" "$Y" "$Z"
"$BUILD/score_frames" receptor.pdbqt prepared-ligand.pdbqt "$FRAMES/frames.bin" pose.pdbqt > energies.csv
python "$B/score_fluctuations.py" energies.csv pose.pdbqt > fluctuation-scores.csv
~~~

可用的 `sampling.json` 内容如下。Python 需要 NumPy 与 SciPy。

~~~json
{"T_K":298.15,"pocket_radius_A":10,"contact_cutoff_A":8,"spring_kcal_A2":0.75,
 "isolated_rms_deg":15,"free_relaxation_ps":2,"stride_ps":2,
 "frames_per_replica":128,"replica_seeds":[17011,27817]}
~~~

受体和配体使用同一坐标系。姿势文件须保留引擎输出的 MODEL/ENDMDL 和原准备配体的原子顺序。可给同一配体提供多个姿势池。程序按行输出池编号（从 0 起）、池内名次（从 1 起）、静态受体相互作用能、配体柔性归一化系数，以及逐帧归一化的能量差，单位 kcal/mol。适用范围是原生 Vina 权重、盒内固定姿势和常规配体，水合配体不支持。

对每个姿势取等权受体帧，向其发布分数加上 $-RT\log\langle e^{-\Delta S/RT}\rangle$。受体谐势决定采样概率。侧链在一个势阱内转动，主链、原子类型和配体姿势固定。轨迹时间是模型弛豫时间；绝对结合动力学需要独立的动力学参数。可用返回的接触检查、独立副本间差异和指数权重有效样本数评估采样。

`score_fluctuations.py` 读取逐帧能量和原顺序的姿势池，输出 `ensemble`（全积分）、`mean_only`（只加帧均值）、`second_order`（再减 $operatorname{Var}(\Delta S)/(2RT)$）和 `effective_frames`。温度默认 298.15 K，可用 `--temperature` 更改。各臂给相同坐标加分，输出姿势顺序保持与输入一致。

十靶点 167 个 Ki/Kd 和 1,112 个同测定分差中，原生、全积分、均值和二阶的靶点等权 MAE 分别为 1.343、1.333、1.331 和 1.335 kcal/mol。全积分的三倍分离对判对数保持 446/725，单分子未经校准的绝对误差从 1.780 升至 1.819 kcal/mol。默认评分沿用原生模型。

## 残基接触在热涨落中保留多少

`contact_profile.py` 用相同轨迹测量一个首姿中各类配体原子对受体残基的接触。选择初始重原子距盒心 12 Å 以内的残基，保留各选中残基的全部重原子。对碳、氮、氧、卤素及其他重原子分别求该类与各残基的最小距离，使用半值距离 4.5 Å、宽度 0.5 Å 的 logistic 函数度量接触。文件含残基标识和通道次序，`static` 是初始结构，`sampled` 是所有采样帧的均值，两者均按残基、通道顺序展开。相似度需在相同受体和同一组特征列上计算。各受体内先求连续 Tanimoto 核，再平均各受体的核，无需在不同蛋白之间建立残基编号对应关系。

~~~bash
python "$B/contact_profile.py" receptor.pdbqt "$FRAMES/frames.bin" pool.pdbqt profile.npz --center "$X" "$Y" "$Z"
~~~

七个新增靶点的 356 个亲和力首姿中，静态与动态平均接触向量的逐分量绝对差中位数约 0.0005。50% 分子指纹加 50% 接触相似度在留双配体时给出 1.3888（静态）及 1.3889（动态）kcal/mol 的分差 MAE，单用指纹的条件模型达到 1.3631 kcal/mol。当前结果支持保留静态与动态接触用于诊断。

## 从显式水轨迹选取受体构象

`observed_states.two_medoids(aligned_xyz)` 接收已配准、原子一一对应的口袋坐标，维度为（帧、重原子、三维坐标）。它对所有帧对穷举两个代表，使各帧至最近代表的平方 RMSD 之和最小，返回两个真实帧的下标、各帧所属状态和完整帧间 RMSD 矩阵。该算法面向小规模轨迹。本次每靶点用 60 帧。输入的长度单位也是输出的 RMSD 单位。

`observed_states.population_score(scores, populations, rt)` 用[受体状态评分入口](../../../docs/RECEPTOR_ENSEMBLE.md)的同一公式沿分数数组的最后一个轴合并受体状态，返回评分及各状态归一化后的指数贡献。分数和 `rt` 使用同一单位，占比和为 1，允许单副本未访问状态的占比为零。三靶点实验中，两个 MD 受体的池内近晶体姿势命中为 1/14，静态受体为 10/14。
