# H017 · 从原件到逐轮误差

[结论与两张图](../README.md) · [方案](../protocol.md) · [从原件生成](../compute.py) · [离线计算](../analyze.py) · [测试](../../../tests/test_feedback_loop.py)

## 取数和分母

使用 [Broad PRISM Repurposing 19Q4 v4](https://doi.org/10.6084/m9.figshare.9393293.v4) 的初筛逐重复读数。[H014 的原件清单与筛选记录](../../H014-replicate-generalization/prism/README.md)列出六份文件的版本、编号、哈希校验及主面板筛法。H017 不另存原件。使用发布的 log₂ 倍数变化作为主终点，替代终点是同组的 log₂(MFI / 该检测板对照 MFI 中位数)。

[H014 的取数函数](../../H014-replicate-generalization/weight_compute.py)按板区分留出和重分组样本。若留出 PREP001，留出数据为 unit 等于 PREP001 且 excluded 为空的组，拟合数据取 excluded 等于 PREP001 的所有组。每折内无共用的入组细胞系标识或药物标识。拟合侧须从完整名单剔除重合对象后重新分组，不能直接拼接其余八个测试集。

| 留出板 | 拟合组数 | 拟合组合数 | 每轮复核 | 留出组数 | 留出组合数 |
| --- | ---: | ---: | ---: | ---: | ---: |
| PREP001 | 52 | 13,520 | 135 | 13 | 3,380 |
| PREP002 | 50 | 13,000 | 130 | 13 | 3,380 |
| PREP003 | 43 | 11,180 | 111 | 17 | 4,420 |
| PREP007 | 69 | 17,940 | 179 | 18 | 4,680 |
| PREP008 | 88 | 22,880 | 228 | 2 | 520 |
| PREP009 | 88 | 22,880 | 228 | 2 | 520 |
| PREP010 | 89 | 23,140 | 231 | 2 | 520 |
| PREP011 | 50 | 13,000 | 130 | 15 | 3,900 |
| PREP012 | 54 | 14,040 | 140 | 11 | 2,860 |
| 单方向合计 | 583 | 151,580 | 1,512 | 93 | 24,180 |

每组有 26 × 10 个组合。三个重复依次充当旧表 A、查询 B、计分 T，共六种有序方向。每折每方向分别拟合和计分。使用 [H015 的去目标列距离](../../H015-error-structure/compute.py)和 [H016 的候选与同分排序](../../H016-audit-budget/compute.py)。复核者只能看到当前链接和读数，按来源核验的分支才取正确指针。模拟器另用正确指针生成初始错误、确认候选池和事后计数。

每个种子、终点和策略下，拟合侧按 909,480 次组合使用加权，留出侧按 145,080 次组合使用加权。留出侧每次都枚举含自身的 $\binom{9}{7}=36$ 个八条子集，共 5,222,880 次计分。各子集先算误差再平均。拟合侧只为每行随机抽一个固定子集，十轮共复核 90,720 次（9.975%）。同一折同一方向的十轮内不重查。折、方向、种子及两个终点之间都有复用。

## 小表怎样还原 MSE？

记 $m$ 为八条旧值均值，$d$ 为最近邻旧值减 $m$，当前链接取出的读数为 $c$，正确旧值为 $x$，另一次读数为 $y$。对任一固定评分对象 $z$，在对应数据上计算

$$
A=\overline{d^2},\qquad B_z=\overline{d(z-m)},\qquad C_z=\overline{(z-m)^2}.
$$

预测为 $f_w=m+wd$。逐行平方再平均，等于

$$
L_z(w)=C_z-2wB_z+w^2 A,\qquad
w=\operatorname{clip}_{[0,1]}(B_c/A).
$$

$A=0$ 时令 $w=0$。只用拟合侧的 $c$ 估权。测试板的 $A,B,C$ 另算，不能套用拟合侧的矩。先分折、分方向计算 $L$ 再汇总，平均权重仅作描述。无需原件即可做下面的计算。

| 输入表 | 行数 | 每行内容 |
| --- | ---: | --- |
| [heldout.csv](heldout.csv) | 108 | 终点、留出板、顺序。test_n 不含 36 倍子集数。test_a 是留出 $A$，old 和 third 前缀分别对应 $x,y$ 的 $B,C$ |
| [baseline.csv](baseline.csv) | 324 | 再分三个种子。n、a 对应拟合侧组合数和 $A$，clean_b、clean_c 对应 $x$，b、c 列对应第 0 轮当前目标的 $B_c,C_c$，wrong 为错链数 |
| [steps.csv](steps.csv) | 32,400 | 再分十种策略和十轮。每轮改向后的 b、c、wrong，以及当轮复核的收支和 edit_gain |
| [overlap.csv](overlap.csv) | 648 | 事后对比分歧优先动态和冻结两种方案，按听从模型概率 50%、100% 分开。含名单交集数和三类记录对末轮 $B_c$ 差的贡献 |

策略名 random 指随机，gap 指按当前模型残差绝对值降序，frozen 指按第 0 轮模型残差和预测改向。尾数表示听从模型的概率（百分数）。followed 是采用模型建议次数，found 是受查时实际错误次数，fixed 为错改对，broken 为对改错，swapped 为错改成另一条错链。指针是否正确按身份计，即便两个读数完全相同。

逐轮必须满足 $E_{\rm new}=E_{\rm old}+\mathrm{broken}-\mathrm{fixed}$。另检查只有听从模型时才可能把正确链接改错或让受查错误保持错误，动态与冻结第一轮完全相同。留板六顺序的 $A,C_x,C_y,L_y(1)$ 分别同 H014 [跨重复表](../../H014-replicate-generalization/prism/cross_route_losses.csv)中 repeat_gap、id_gap、repeat_mean、repeat_one 核对。两种分母同 [H014 留板折表](../../H014-replicate-generalization/results/cross_routing_folds.csv)核对。

## 两种差值的分解

**库内降幅**按先改目标、再拟合的实际次序计算。旧模型权重为 $w$，新权重为 $w'=w+\delta$，记录改变量为 $e=c'-c$。未复核行取 $e=0$。

$$
\begin{aligned}
K &= L_c(w)-L_{c'}(w)=\overline{2e(f_w-c)-e^2},\\
R &= L_{c'}(w)-L_{c'}(w')=2\delta(B_{c'}-Aw)-A\delta^2.
\end{aligned}
$$

原件脚本只对改动的行计算平方残差差值，除以整个拟合侧的组合数得到 edit_gain。离线脚本用矩重算 $K$ 并核对。最小二乘投影保证 $R\ge A\delta^2$，若 $0<w'<1$ 则取等。动态且完全听从模型时还有 $K\ge0$。按来源纠正或按冻结模型改向时，针对上一轮计分模型的 $K$ 可以为负。

**留板差额**中目标固定。单轮误差下降为 $2\delta(B_z-Aw)-A\delta^2$，这里的矩取自测试板。两种留板任务的降幅相差 $2\delta\overline{d(y-x)}$（再测减重建）。用旧值和用再测读数定权，最优解可以不同。

事后将第 10 轮动态组 D 对冻结组 F 的旧值 MSE 差按名单拆分。对两组都复核、仅 D 复核、仅 F 复核三类记录，分别计算

$$
b_S=\frac{1}{n}\sum_{i\in S}d_i(c_{D,i}-c_{F,i}).
$$

两组都未查的记录对差额贡献为零。三项相加等于拟合侧 $B_D-B_F$。在每个折与方向内，将每项乘以同一个系数

$$
\frac{w_D-w_F}{B_D-B_F}
\left[A_{\rm test}(w_D+w_F)-2B_{x,\rm test}\right]
$$

再按留出组合数汇总，三项之和恰等于动态减冻结的留板旧值 MSE。若两组 $B$ 相等，内点按斜率 $1/A$，截断处或退化时取 0，总差仍为零。名单差异同时受前几轮排序和改向影响。

## 输出与核验

- [paths.csv](../results/paths.csv) 共 660 行。第 0 至 10 轮的当前库、固定旧值、留板重建和再测 MSE 分别为 current、clean、old、third。每行收支只计当轮，wrong 计全库。weight 按拟合侧组合数加权。
- [summary.csv](../results/summary.csv) 共 60 行。first_three、passes、net_pass 分别检查最初三步、是否存在至少三步连续背离、终点相对起点是否满足相同方向。start、end 是最长区间的首末步编号，并列取最早，无符合步时留空。change 为终点减起点，gain 为累计下降量，正号含义相反。
- [feedback.csv](../results/feedback.csv) 共 12 行。old_vs_start 和 old_vs_frozen 均为动态组减对应参照，worse 指后者超过绝对容差。both、dynamic、frozen 是上述三项。
- [sensitivity.csv](../results/sensitivity.csv) 共 156 行。只分析分歧优先、听从概率 50%。每个终点和种子给出主要汇总、留出端九板等权、九个单板、九次略去一个计分折、六种顺序各自的结果。略去一折和等权计算都保留原拟合轨迹。

在仓库根目录按[主文命令](../README.md#复算)检查。带 --source 时通过 H014 校验原件哈希并重建全部小表。--check 只核验，不写文件。源表的计数、键和顺序必须一致，浮点数绝对容差为 $10^{-10}$。离线复算从保留十二位小数的小表出发，按文本比对全部输出。原件复算不带 --check 时会覆盖小表和结果。绘图单独读取结果表，正文为霞鹜文楷 Regular，标题为 Medium，数字为 STIX Two Text。
