# H022 原件、分母与计算

## 来源

Liu、Begik 等，2019，[Nature Communications](https://doi.org/10.1038/s41467-019-11713-9)，图 2、3 的 Source Data。Ni、Xu 等，2024，[Bioinformatics](https://doi.org/10.1093/bioinformatics/btae375)，表 1 与补充表 S1、S8、S9。两篇原文使用 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 许可。这里整理了原预测的部分字段和汇总数字，重新编号、计算配对损失和交叉留出结果。文章原文、原附件与中间预览图不入库。

| 下载原件 | 存放在 data/raw/tier1_fulltext 下 | 校验内容 |
| --- | --- | --- |
| [Liu 等图表源压缩包](https://pmc-oa-opendata.s3.amazonaws.com/PMC6734003.1/41467_2019_11713_MOESM4_ESM.zip) | H021/41467_2019_11713_MOESM4_ESM.zip | 嵌套图 2 压缩包的模型比较表，图 3 下 epinano 目录六份样本 |
| [Ni 等正文](https://pmc-oa-opendata.s3.amazonaws.com/PMC11211211.1/PMC11211211.1.xml) | H022/PMC11211211.xml | 表 btae375-T1 列名、六行表值和数据集名 |
| [Ni 等补充资料](https://pmc-oa-opendata.s3.amazonaws.com/PMC11211211.1/btae375_supplementary_data.pdf) | H022/btae375_supplementary_data.pdf | 第 4 页表 S1，第 7 页表 S9 已对照页面图像。脚本只核指纹及 S9 转录常量，不冒充独立读表 |

三份 SHA-256 固定在[提取脚本](../extract.py)。Liu 等论文正文另见 [H021 清单](../../H021-anomaly-evidence/data/sources.csv)。本项目于 2026 年 12 月 27 日查阅。以下命令在仓库根目录运行。第一行只用仓库小表，第二行从本地原件重算后逐表核对。去掉 --check 才会写表。绘图另需 Matplotlib、霞鹜文楷和 STIX Two Text，沿用 H016 的字体和配色。

~~~powershell
python -B -X utf8 propositions/H022-error-information/analyze.py --check
python -B -X utf8 propositions/H022-error-information/analyze.py --source data/raw/tier1_fulltext --check
python -B -X utf8 propositions/H022-error-information/plot.py
~~~

## 图 2 逐位置配对

[paired.csv](paired.csv) 的原件是 Epinano_model_comparison.csv.gz。按 Ref、Window 和 Kmer 确定位置，按 sample 标定两种已知状态。97 个位置各两行、每行十套分数，原表共 1,940 行。ref 是来源标签的数字部分，pair 为本项目顺序编号，state 为修饰状态。current 是 meanCurrent，joint 是 meanCurrentmis3del3q3，errors 是 mis3del3q3，mis_q 是 mis3q3。mis、del、q 为中心位置错配率、缺失率、识别质量分，后缀 5 表示使用连续五个位置。各预测列取 ProbM。positive_calls 是原 prediction 列按相同特征顺序拼成的十位字符串，保留开头的零。原模型硬判定与 ProbM 超过 0.5 并非总是一致，结果列 call_threshold_disagree 单独计数。

[positions.csv](../results/positions.csv) 按位置等权复算，逐一给出全样本、四个来源和删除一个来源的结果。better / worse 按一对状态的平均损失比较，wrong_to_right / right_to_wrong 按单条硬分类比较。ranked 只统计严格大于，平局单列。位置之间未必独立，四个来源也可能共享同次测量。逐来源结果是敏感性检查。不能把这些范围当置信区间。

## RedNano 的对照

[转录表](rednano.csv)中 BE、RS 和 BE+RS 对应识别错误、原始电流与合用。IVT 为原作者体外材料的读数级结果，另外两组为位置级。表 S1 指出体外材料以第 1 次训练、第 2 次测试，拟南芥以第 1 次训练、第 2、3 次测试，人细胞以第 1、2 次训练、第 3 次测试。正文 3.4 的消融使用共同范围，没有逐行验证相同测试清单，不能把样本总读数当作表 1 分类数。拟南芥以已有清单与材料状态定义标签，人细胞用其他检测形成阳性清单，其余候选按阴性处理，可能漏标。增加输入也涉及网络分支和容量变化。人细胞数据还用于架构选择。

[复算表](../results/rednano.csv)对两种单项分别计算 1 − 合用错误率 / 单项错误率，以准确率末位半单位向两侧取最不利、最有利端点。delta 列均为合用减对应单项的原始差。四位小数取整范围不包含抽样、选模型或漏标不确定性。

## 图 3 酵母重复

[samples.csv](samples.csv)列出六份输出各自的位置数。源表 sample 列只是材料标签。野生型（WT）不等于所有位置都是阳性，阴性对照（KO）也不能直接用作每个位置的逐项化学裁决。原文图 3 的图注一处写 61,363，正文结果和方法均写 61,163。结果段要求六份至少各一条读数，方法中又提到至少五条。本研究按共同键取交集，主分母为确实可从六份表重建的 61,163。另要求六份中心位置覆盖量都至少为 5 或 10，得到 29,853 和 17,281 个位置。覆盖量取 Coverage 的五项中第三项。三组嵌套。

- [recurrence.csv](recurrence.csv) 按各份 KO 的 ProbM 严格大于 0.5 计数。对有 m 个位置、三组高分数分别为 a、b、c 的层，均匀独立落位时的三重交集期望为 abc/m²，各层相加。分层依次为空、相同 Kmer、相同 Kmer 加三份 KO 各自覆盖量向下取整的 log₂。最后一项是在看到初步结果后补加的检查。主样本中有 589 个单位置小层，其重合完全固定。随机对照没有控制所有局部序列或技术因素。
- [control.csv](control.csv) 记录 KO 留一预测的平方损失和。[transfer.csv](transfer.csv) 是后加的跨组检查，保持 WT 的测试对象和基准不变，另用两份 KO 的逐位置平均预测，最后一列再加上训练材料两组的整体均值差。两个训练重复都不包括相应的留出材料。结果见[跨组汇总](../results/transfer.csv)。
- [moments.csv](moments.csv) 逐划分记录目标 D、估计 X 的和、平方和及乘积和。D 是各组各一份留出的 WT 减 KO 得分，X 是另外两份 WT 均值减另外两份 KO 均值。用这些量精确重建零预测、全局均差和逐位置差的平方损失。将所有划分的误差分别平均再取比例。mean_centered_product 在每一划分内先去均值。用全部留出答案计算的最佳统一倍数是事后描述，不能计为测试成绩。
- [contributions.csv](contributions.csv) 只用主样本。固定各次留出的预测和基准，对每个位置计算九次平均的平方损失减少量，再汇总贡献最大的 363 个、其余有改善的和未改善的三组。离线检查核对各组极值的顺序，并用按留出汇总的净改善独立核对按位置求和的结果。原始压缩包可重建排序。[bound.csv](../results/bound.csv) 保留两个下界。只利用分数在 0 到 1 之间，每个位置最多贡献 1，故 363 个位置之外至少贡献 1 − 363 / 1,399.47 ≈ 74.06%。利用实际排序，界限收紧到 1 − 103.01 / 1,399.47 ≈ 92.64%。两者均针对已经得到的分数，移除位置后不重新计算全局基准。
- [计算前写下的比较范围](../protocol.md)与后加的覆盖分档、跨组对照、贡献排序、事后最佳倍数分开。全体位置上的结论不能代表已知阳性小群体。本研究只处理原作者发布的数值，读数和预测上游的依赖关系无法全部去除。
