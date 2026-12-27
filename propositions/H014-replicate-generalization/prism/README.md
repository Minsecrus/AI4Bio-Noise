# H014 · PRISM 逐重复读数的来源与复算

[结果与逐板比较](report.md) · [计算前方案](protocol.md) · [H014 总览](../README.md)

在十个候选、八个训练标签的设定下，把 eLife 严格留出选出的均值法和允许重叠选出的单近邻带到 PRISM，分别用 PRISM 的标签重新预测。**在未见组合上，单近邻的总体均方误差比均值法高 58.19%。** 若在 PRISM 其余板上重新选方法，两种评估在九次留板中都选均值法，选择代价为零。58.19% 只描述固定两种方法的外部差距。

## 原件与重复的含义

使用 [Broad DepMap PRISM Repurposing](https://depmap.org/repurposing/) 初筛的 [19Q4 Dataset，Figshare v4](https://doi.org/10.6084/m9.figshare.9393293.v4)。[版本元数据](https://api.figshare.com/v2/articles/9393293/versions/4)标注 2019 年 12 月 17 日。下表列出六份原件，文件名均加前缀 `primary-screen-`。[extract.py](extract.py) 的 `FILES` 固定文件编号和 SHA-256。

| 文件名后缀 | Figshare 文件编号 | 用途 |
| --- | ---: | --- |
| `readme.txt` | 20237700 | 字段与处理顺序 |
| `logfold-change.csv` | 20237703 | 主终点，逐重复 log₂ 倍数变化 |
| `primary-mfi.csv` | 20237706 | 荧光强度中位数，另算对照归一化终点 |
| `replicate-treatment-info.csv` | 20237712 | 处理、位置、检测板与对照列 |
| `cell-line-info.csv` | 20237718 | 细胞系标识和 STR 标记 |
| `pooling-info.csv` | 20237721 | 核对 HTS 的 STR 标记 |

本文用“板”指 `compound_plate` 的分层。同一板在列元数据中有三个 `detection_plate` 编号 X1、X2、X3。HTS 的行元数据还分 DP7、DP8 两个 `detection_pool`。原文扩展数据图 1b 说明 HTS 中每个来源板对应六块物理检测板。我们按列标识区分三次重复，不能把它们解释成三块物理检测板或跨板独立的三个全局批次。没有使用合并重复后的文件。

[Corsello 等的论文](https://doi.org/10.1038/s43018-019-0018-6)在[公开 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC7328899/) 的 *Data processing* 一节说明先做 ComBat 校正，再合并重复。v4 文件说明也明确逐重复主终点已校正。这里的严格留出仅指预测器看不到待测组合的目标标签。发布方的联合校正可能用过该读数，无法据此保证上游处理独立。

## 从原表到完整组

1. 主终点有 578 行、14,081 个读数列。17,058 条处理元数据中，HTS 的 12,465 个 `experimental_treatment` 列全部在主终点表头。逐列筛选名义 `dose = 2.5` 后剩 11,841 列，对应 3,947 个板内位置。要求 X1、X2、X3 各一次，且三列的标识、名称和结构字符串完整一致。PREP013 的 L07 缺结构字符串，剩 3,946 个三联。
2. 在上述三联中，名称忽略大小写相同、`broad_id` 前两段相同或 `smiles` 完全相同，只要满足一项就排除该组重复位置的全部成员，剩 3,776 个位置。没有进一步判定化学等价性。
3. STR 通过且 `row_name` 与 `depmap_id` 一致的有 568 个细胞系。按[方案](protocol.md)规范化 CCLE 名称，与 eLife 十个名称匹配后排除 9 个，剩 559 个。仍可能有别名、相关亚系或与 GDSC 共用的细胞系。
4. 按原板分层，以 `H014P:drug:` 加完整 `broad_id` 的 SHA-256 排序，每 26 个位置组成一个面板。每板首个为主面板，后续为扩展面板。每个面板取 26 × 3 个读数全部有限的细胞系，以 `H014P:cell:` 加 `depmap_id` 的 SHA-256 排序，每十个一组。两次分组均舍去尾数，不用后续面板替换缺失的主面板。

| 样本 | 可评分面板 / 预选面板 | 十细胞系组 | 不同细胞系 | 药物与细胞系组合 |
| --- | ---: | ---: | ---: | ---: |
| 主面板 | 9 / 13 | 93 | 450 | 24,180 |
| 扩展面板 | 87 / 126 | 1,390 | 547 | 361,400 |

PREP004、PREP005、PREP006、PREP013 主面板分别有 0、9、0、4 个完整细胞系。在全部 578 行中，PREP004 入选的每列至少有 228 个非缺失读数，PREP006 每列至少有 262 个。两块板各自都找不到同时具备 78 个读数的合格细胞系。每板取前两个位置拼接的跨板面板也有 0 个完整细胞系，无法计分。单凭缺失情况无法定位具体质控环节。结论限于完整组，且各面板共享板或细胞系，不能把这些组合当作独立重复做显著性检验。

## 计分与核验范围

每组轮换三个重复作训练来源，在该重复上剔除目标位置，用其余 25 列计算欧氏距离，同距按 `depmap_id` 排序。其余两个重复分别计平方误差。给定 4 或 8 个训练标签，严格留出时只从另九个候选中抽取，强制重叠时加入查询对象恰好一次，其余标签从另九个候选中无放回抽取。均匀抽样的误差是前两项按 `1 − k/10` 与 `k/10` 加权之和。总体先按组合等权平均各方法的误差，再算相对变化。

替代终点在同一细胞系、同一检测板内计算 `log₂(MFI / 对照 MFI 中位数)`，要求至少 16 个有限正值的 `vehicle_control`。沿用主终点选出的整组样本，全部 93 组可算。此项归一化不跨重复借用读数，但样本筛选和终点处理方式仍有影响，两套结果之差不能单独归因于 ComBat。

- [coverage.csv](coverage.csv) 记录筛选计数。[panels.csv](panels.csv) 记录各面板完整数、整组数与使用数。两个 SHA-256 分别对实际入组的细胞系 ID 和面板的完整药物 ID 按选取顺序计算，使用 UTF-8、换行符 LF 连接，末尾无换行。
- [errors.csv](errors.csv) 按面板、训练来源、标签数、方法列出两种条件下的误差。`main`、`extension` 为主样本和扩展样本，`mfi`、`common` 为共同组的替代终点和发布终点，`first` 单列 PREP001 首组。`exclude_PREPxxx` 从其余主面板的完整名单中剔除测试板实际入组的细胞系，再重新分组用于选方法。看到[连续调权](../results/weights.md)的主结果后，另在同一批细胞系上用替代终点重做全部折次，见 `mfi_exclude_PREPxxx`。重分组前保留原分组的尾数，原有 3,312 行误差未变，追加 1,242 行。
- [compute.py](compute.py) 通过近邻排名权重的二阶矩计算全部子集的平均平方误差。[verify.py](verify.py) 独立读取细胞系、处理和两个读数矩阵四份原件，重新筛样、逐列删除目标特征，直接枚举 4、8 标签的全部 210、45 个子集。核对 `main`、`mfi`、`common`、`first` 共 504 行，覆盖三个训练来源、三种方法和两种标签数，绝对容差为 10⁻¹²。扩展样本和留板选法未做独立穷举。

## 在仓库根目录复算

仅用 Python 标准库即可检查方案摘要、三张小表及[结果报告](report.md)。[测试](../../../tests/test_prism.py)在装有 NumPy 时还用合成数据核对两种算法、同距规则、目标列排除和留板后重分组。两条命令都不需要原件或网络。

```sh
python -B -X utf8 propositions/H014-replicate-generalization/prism/analyze.py --check
python -B -X utf8 -m unittest discover -s tests -p test_prism.py -v
```

从原件核验需要 NumPy。首条命令只下载缺失的文件，缓存到忽略目录 `data/raw/tier1_fulltext/H014-prism/`，并校验全部六份原件。已有缓存可去掉 `--download`。前三条命令均可用 `--source` 指向另一份原件目录。

```sh
python -B -X utf8 propositions/H014-replicate-generalization/prism/extract.py --download --check
python -B -X utf8 propositions/H014-replicate-generalization/prism/compute.py --check
python -B -X utf8 propositions/H014-replicate-generalization/prism/verify.py
python -B -X utf8 propositions/H014-replicate-generalization/prism/analyze.py --check
```

需要重建文件时，依次运行不带 `--check` 的 `compute.py` 和 `analyze.py`，分别写回三张小表和报告。计算前的[方案](protocol.md)由提取和离线分析脚本校验 SHA-256，未公开预注册，也没有第三方时间戳。
