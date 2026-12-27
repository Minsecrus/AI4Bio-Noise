# H014 跨平台检验 · 训练重叠的影响取决于命中概率

[完整结果](report.md)　[选样设计](protocol.md)　[回到 H014](../README.md)

**同样取八个标签，候选池大小足以改变结论。** 在 GDSC 双向跨平台预测的 LN_IC50 终点上，十个细胞系抽八个时，3NN 的重叠偏差为 0.317460，超过严格留出下标签数从四增至八的改善 0.159479。从 716 个细胞系均匀抽八个时，重叠偏差降到 0.004353，小于增加覆盖带来的 0.164972 改善。固定后一个候选池，人为把同组合命中概率提高到 80% 时，低估又从 0.128% 增至 9.16%。

在十个细胞系一组的 71 组中，3NN 均出现正的重叠偏差，其中 59 组的偏差超过覆盖改善。相同预算下，主研究的 1NN 反超 3NN 现象只在 9 组出现，双向合并后没有保留。总体最优的模型仍然有变化，严格留出下是均值基线，允许重叠后是 3NN。不同终点、不同候选池或各个方向的结果请分别看表。

## 原始来源与选择

原始文件为 Wellcome Sanger Institute 的 Genomics of Drug Sensitivity in Cancer 发布版 8.5，2023-10-27 版本。两份均直接读取官方归档，SHA-256 在 [extract.py](extract.py) 内锁定。

| 原表 | 读取范围 | 字段 |
| --- | --- | --- |
| [GDSC1 fitted dose response](https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/GDSC1_fitted_dose_response_27Oct23.xlsx) | Sheet 1，A1:S333162 | A、C、D、F、H、I、N 至 Q |
| [GDSC2 fitted dose response](https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/GDSC2_fitted_dose_response_27Oct23.xlsx) | Sheet 1，A1:S242037 | 同上 |

匹配要求见[设计](protocol.md)。每个平台的细胞系编号与 COSMIC 编号须一一对应。对应曲线编号必须不同，药名必须相同，另筛选跨表药物编号也相同的 23 种重算。eLife 主面板排除清单来自其 [S3 附件](https://doi.org/10.7554/eLife.60352) F 列，见脚本中的 EXCLUDE。每个平台的有效行数、共同药名数和最终细胞系数记录在 [counts.csv](counts.csv)。只取共同覆盖最高且数据完整的部分，结果可能偏向常测对象。

跨平台的差异可能来自批次、量程、检测及拟合。这里检验公开数据上相同评估问题的迁移性，不用跨平台读数差充当同一检测的重复测量下限。每个细胞系作为目标时，要求已知训练平台上它对其余 25 种药物的读数。展现的是已知细胞系的新组合预测，不涵盖全新细胞系。

[Sanger 的 GDSC 数据说明](https://depmap.sanger.ac.uk/documentation/datasets/drug-sensitivity/)指出，两个平台分开处理，每个平台内部的曲线共同拟合。这里的严格留出发生在发布表上，本项目不把目标组合标签交给预测器，也未从原始观测重拟合上游曲线。无法断言目标记录未影响上游参数。两个方向提供敏感性检查，不能当成两个独立验证集。

## 量程复核

完全匹配为零后，另做了事后核查。选取高覆盖药物之前，100 种共同药名有 72,077 对同药同细胞记录，其中 61 种、45,957 对的药物编号也一致。容差放宽到 10% 仍无一对上下限同时匹配。GDSC2 相对 GDSC1 的下限比值中位数约 0.256，上限为 1，跨度比约 3.904。即使允许每对各选一个正倍数，同时缩放其两个端点，也只有 301 对能进入 10% 容差，均在同编号子集和完整面板之外。单一换算倍数无法解释完整面板的差异。

[量程表](ranges.csv) 按全部匹配、完整面板以及两者各自的同编号子集计数。提取器按工作表存储的十进制数读取 MIN_CONC 与 MAX_CONC，核对正值与顺序。相对容差 ε 取 0、10⁻⁶、1% 和 10%，要求 `|a−b| ≤ ε × max(a,b)`，不加绝对容差。min_match、max_match 和 both_match 分别计下限、上限及两者同时通过的对数。

span_match 对上限除以下限的跨度用同一容差判定。rescalable 允许每对单独选一个正倍数，使两端均在容差内。令 p、q 分别为下限比与上限比，t = 1−ε，倍数必须同时落在 [tp, p/t] 和 [tq, q/t]。两区间相交等价于 `min(p,q) ≥ t² × max(p,q)`。这是能匹配的对数上限，不代表已鉴定出计量单位。[比值表](ratios.csv) 各列均为先按每对计算、再对组合取中位数。

## 怎样复算

在仓库根目录运行。首条只使用 Python 标准库与本目录的 [counts.csv](counts.csv)、[ranges.csv](ranges.csv)、[ratios.csv](ratios.csv) 和[组别汇总](errors.csv)，可离线核对所有报告表格。去掉 `--check` 可重写报告。

```powershell
python -B -X utf8 propositions/H014-replicate-generalization/external/analyze.py --check
```

从原始文件完整重算时，首行下载两份公开附件到已忽略的本地缓存，保存配对表并重建三个筛选与量程汇总。若已有原件和配对表，可跳过首行直接运行第二行，核对本地汇总与原件是否一致。计算与独立核查需要 NumPy。提取器仅适用于上述 SHA-256 对应的两份 XLSX。

```powershell
python -B -X utf8 propositions/H014-replicate-generalization/external/extract.py --download
python -B -X utf8 propositions/H014-replicate-generalization/external/extract.py --check
python -B -X utf8 propositions/H014-replicate-generalization/external/compute.py --check
python -B -X utf8 propositions/H014-replicate-generalization/external/verify.py
python -B -X utf8 propositions/H014-replicate-generalization/external/analyze.py --check
```

[compute.py](compute.py) 以细胞系标识和固定字符串 H014 的 SHA-256 排序，依次每十个一组。alternate 更换字符串重分组，same_id 保持原分组只换药物范围，all 使用全部 716 个细胞系。全池比较和同编号敏感性分析是在检查原表覆盖后补充的。每一列轮流作为目标，从其余列计算欧氏距离。同一组合被选中时必为第一近邻，脚本检查了不同细胞系的特征是否有完全重合。对其他细胞系等距时按标识顺序处理。

**如何算遍所有子集。** 设候选数 n、均匀抽取 k 个、取最近的 m 个。第 m 个近邻位于距离次序第 r 名的概率为

    C(r−1,m−1) × C(n−r,k−m) / C(n,k)

固定 r 后，前 m−1 个邻居相当于从前 r−1 个候选无放回简单随机抽样。用前缀和、前缀平方和和有限总体方差求预测误差的二阶矩。强制重叠时固定自身，把其余 k−1 个位置和 m−1 个邻居按同一公式处理。每个测试对象先算 MSE，再在组内取均值。[verify.py](verify.py) 对 9 和 13 个其他候选的构造数据逐子集穷举，并从第一组真实数据独立复算 GDSC1 → GDSC2 的八标签 3NN 结果。另用有理数直接求区间交集，核对量程完全相同、倍数换算和容差边界等构造例。

[errors.csv](errors.csv) 每行是一种终点、分组方案、组别、训练平台、标签数与方法的预期误差。heldout_mse 对应命中率零，exposed_mse 对应命中率一。中间概率 q 时，依次乘以 1−q 与 q 相加。低估比例以严格留出误差为分母。这是对已选面板的精确条件平均，不能当作独立样本推断。
