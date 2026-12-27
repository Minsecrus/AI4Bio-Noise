# H014 · NCI HTS384 同量程重复读数检验

[结果表](report.md) · [计算前的方案](protocol.md) · [改变分组](partitions.md) · [重新调权](weight_partitions.md) · [回到 H014](../README.md)

**在 NCI 的同一量程上，沿用 eLife 两种选择的差距很容易反转。** 预测未见组合时，单近邻相对均值的 MSE 在主分组高 2.54%，重新分组后低 2.09%。若只根据 NCI 自身的分数选方法，七个设定都在严格留出下选三近邻、允许重叠下选单近邻。两条规则在主分组上重新按未见组合计分，单近邻比三近邻高 12.02%。后一个比较用同一面板选法和计分，不能视作再次外部验证。

## 原表与字段

NCI 将 HTS384 列为原 NCI-60 筛查的后继。此处的目录名和早期方案标题沿用细胞系面板的简称，全部计分只用 HTS384 发布表。原方案保留计算前的文本及指纹。

来源为美国国家癌症研究所 DTP 发布的 [HTS384 Growth Inhibition Data](https://wiki.nci.nih.gov/spaces/NCIDTPdata/pages/998965250/HTS384%2BGrowth%2BInhibition%2BData) 的 September 2026 Release。用 [HTS384_DOSERESP.csv 第 3 版](https://wiki.nci.nih.gov/download/attachments/998965250/HTS384_DOSERESP.csv?version=3&modificationDate=1790099021997&api=v2) 的全部 446,805 行记录。文件有 38,336,989 字节，SHA-256 见[方案](protocol.md)及[提取代码](compute.py)。原件缓存在仓库忽略目录 `data/raw/tier1_fulltext/H014-scout/`。同页的 [单点表](https://wiki.nci.nih.gov/download/attachments/998965250/HTS384_ONECONC.csv?version=3&modificationDate=1790099047538&api=v2) 仅发现一个 NSC，未用于预测。

按发布页的 General Comments 和 File Column Headers 定义，EXPID 标记不同实验，同一编号内的细胞系同期记录。PANELNBR 和 CELLNBR 合用是原表内细胞系的唯一键。NSC 是系列内编号，官方说明不保证每个编号都代表一种唯一化学结构。这里比较相同 NSC、单位、上限与全部五个公开测量点。LHICONC 和 LCONC 为以 10 为底的对数。对齐精度止于原表发布的小数，无法验证更高精度的对应关系。M_GIPRCNT 为发布的生长百分数均值，允许负值。五点等权平均是本研究定义的统计量，不与 eLife 的归一化信号或 GDSC 的 LN_IC50 合并。

官方页面同时写有 HTS384 于 2024 年 1 月启动，以及 EXPID 年份示例为 00–21。文件出现以 20、22 等开头的编号，主对的两个编号也以 22 开头。这里保留原标识，不据此推断日期或先后。另以 24、25、26 开头的编号单列拼接对照。这不是对早期记录来源的裁决。

同一标识内的发布均值可能已经合并若干读数。不同实验号不保证误差彼此独立。是否重测和记录是否完整也可能与观测结果相关。NCI 的细胞系和 NSC 与 eLife、GDSC 的对象可能重合，未做跨数据库的同义名、谱系或结构去重。NCI 页面另列四个细胞系的身份说明。按方案另算剔除 SNB-19、U251 并重新分组的结果，这项对照不能消除所有身份问题。

## 计算与追溯

1. [计数](counts.csv)中 `excluded_rows` 是遍及 65 个 EXPID 的特殊编号 NSC 123127 所占行数。其余记录构成 85,254 组五点数据，4,559 组缺至少一个读数，80,695 组有完整读数。56 对实验号至少共享一个符合条件的 NSC。按各对共享 NSC 数选主对，按覆盖选 26 个 NSC。每个方案的排序、两侧编号和共同覆盖数见[标识表](identifiers.csv)。量程指纹由五个按升序排列、去除小数末尾零的十进制值以 `|` 拼接后计算 SHA-256。
2. [细胞分组](groups.csv)中 `order` 标明哈希顺序，`tail` 是不足十个的尾组，主分析舍去 LOX IMVI，改分组舍去 RXF 393。仅限 24 个完整细胞系的两项比较使用相同的 20 个细胞系。组别和配对编号均由完整性决定，未用预测误差选取。
3. [误差表](errors.csv)每行是一种设计、一个十细胞系组、一个训练方向、一种标签数和一种方法。`train_side=1` 指按标识表的 exp1 训练、exp2 测试，2 则反向。每个查询分别枚举十选四的 210 个和十选八的 45 个子集。以 8 个标签为例，严格留出 9 种，强制重叠 36 种，各自先平均平方误差。各组和方向等权汇总，不对逐组相对变化取平均。
4. [独立算法复算](verify.py)从原表另取主对，显式去掉目标列后对每个训练子集重排距离，先求预测再计误差。它核对主面板 5 组、2 个方向、2 种标签数、3 个方法、2 个重叠条件，共 120 个分组误差。两条实现都由 AI 完成。

方案 SHA-256 为 `7e09e741b11e3b1dd0ae4d198b1eb13fdbd56f0189f4832c9e5b394df9979828`，按 UTF-8 和 LF 计算。指纹只检查文件是否变化，无法单独证明写作时间。

## 复算

在仓库根目录运行。前两行不需要本地原件，均只用 Python 标准库。第三行缺文件时下载，已有文件时只读校验。去掉 `--check` 可重建各自的输出。

```powershell
python -B -X utf8 propositions/H014-replicate-generalization/nci60/analyze.py --check
python -B -X utf8 -m unittest discover -s tests -p test_nci60.py
python -B -X utf8 propositions/H014-replicate-generalization/nci60/compute.py --download --check
python -B -X utf8 propositions/H014-replicate-generalization/nci60/verify.py
```
