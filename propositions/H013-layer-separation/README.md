# H013 · 评估差、测量限制与剩余难度能否拆开？

[复算表](results/layers.md) · [比较图](results/ladders.png) · [比较规则与修订记录](protocol.md) · [数据定义](data/README.md) · [主比较原文复核](source_review.md) · [新数据实测 H014](../H014-replicate-generalization/README.md)

**收集的 37 条阶梯中，8 条能比较同方法、同样本和同一指标的评估差，没有一条能按原方案算出遮蔽份额。** 这一结果描述本次选取的 102 行数据。8 条中 5 条来自同一篇数字病理研究，另外 3 条来自同一篇亲和力研究，且其中一对数值在两个子领域重复出现。

## 证据能支持什么

| 问题 | 可直接查到的结果 | 边界 |
| --- | --- | --- |
| 按站点重新分折有多大影响？ | [数字病理研究](https://doi.org/10.1038/s41467-021-24698-1)中，BRCA 祖先预测的 AUROC 从 0.798 降到 0.507。另四个选例降幅从 0.076 到 0.274 | 论文全部 58 项特征的平均降幅为 0.069。五个例子不能当作总体随机样本 |
| 更换训练集后，模型变化一致吗？ | [CASF2016 全部 285 个对象](https://doi.org/10.1038/s42256-025-01124-5)中，Pafnucy 的五次 RMSE 均值从 1.1280 升到 1.4836。图 5 的 GEMS 在全体由 1.2226 升到 1.2748，在其中 144 个低相似对象上由 1.4828 降到 1.3666 | CleanSplit 去掉 711 个潜在泄漏复合物并另去 1,451 个训练冗余。没有等量随机删除对照，难以分出各自作用。GEMS 配置编号也变了，只作并列 |
| 把物理检查加入对接成功判据会怎样？ | [Astex 的 85 个对象](https://doi.org/10.1039/d3sc04185a)中，DiffDock 从 72% 降至 47%，Vina 从 58% 降至 56% | 新增判据分别筛去约 25、2 个百分点。换测试集的 12% 不能再串成一次去泄漏效应 |
| 绝对表达高相关能证明抓住了变化吗？ | [模型评测](https://doi.org/10.1126/sciadv.aed3414)多数数据集高于 0.95。[另一研究](https://doi.org/10.1101/2025.02.20.639398)匹配和错配条件的板间相关中位数分别为 0.975 和 0.915 | 两个中位数之差不能当作指标带宽。缺同样本预测和变化量对照 |
| 结构预测已到顶吗？ | [CASP14](https://doi.org/10.1002/prot.26237)最容易一端的趋势线约 95，历届趋势截距约 90 | 两个近似值没有给出同对象的独立重复，无法作到顶判定 |
| 清洗后重复一致性必然提高吗？ | [ChEMBL](https://doi.org/10.1021/acs.jcim.4c00049) 中 Ki 的 Kendall τ 从 0.43 降到 0.27，进一步排除问题检测后升到 0.67。IC₅₀ 清洗后从 0.51 升到 0.71 | Ki 最后只剩 9 对检测。IC₅₀ 从 38,022 个点减少到 340 个。保留样本改变，见 [H005](../H005-cleaning-coverage/README.md) |

## 先平均预测与先算误差有差别

[原始附件复算](results/casf.md)修正了一个仅靠正文难发现的混用。原来的 Pafnucy 1.046 先集成预测再评分，另一侧 1.484 则先给五次运行各自评分再平均。统一用图 3 源表的五次 RMSE 均值后，增量从原先约 0.438 改为 **0.3556**。这两个汇总顺序在数学上不等价。

GEMS 的两种划分也要在同一图内并读。图 3 的过滤值 1.3076 不能和图 5 中的 1.2226 配对。补查发现的额外方法与子集单列在附表，不扩大原 102 行的覆盖率分母。

这里还可以直接检验测试样本构成的作用。保持 GEMS 预测不变，用五次 **MSE** 的均值比较两种模型，给低相似子集的总权重超过 64.50% 时，CASF2016 上清理后模型的误差就更低。CASF2013 要超过 74.55%。[两套测试集](results/casf.md)实际占比分别为 50.53%、51.79%。这些阈值取决于评价权重与输入分数的舍入，不能据此推断新数据的构成。

## 两种测量误差不能混用

[Ross 等的表 3 与补充表 5 讨论段](https://doi.org/10.1038/s42004-023-01019-9)给出下列量，单位为 kcal/mol。

| 读数 | 数值 | 如何得到 |
| --- | ---: | --- |
| FEP+ 回顾性基准两两 RMSE | 1.25 | 13,732 个成对预测，按图中配体数加权 |
| 跨检测两两 RMSE | 0.91 | 62 对检测的实验再现性调查 |
| 同一检测内重复的标准差汇总 | 0.23 | 15 项检测、350 个化合物的标准差均方根 |
| 同一检测内两读数之差的 RMSE 估计 | 约 0.33 | 原文用 √2 × 0.23 近似 |

原文图 3 附近一处正文写为 1.26，以上沿用表 3 的 1.25。模型值与跨检测值的算术差为 0.34，与检测内估计值的算术差为 0.92。**0.92 是差值。** 两套实验和模型基准未按同一对象配对，不能据此写成模型已贴近批内精度。排序指标也须另看，模型与跨检测调查的 Kendall τ 分别为 0.51 和 0.71。

[Kalliokoski 等的方法段](https://doi.org/10.1371/journal.pone.0061007)明确对成对差统计量作了 √2 换算。其 pIC₅₀ 的 σ 为 0.68，截断拟合的 pKi σ 正文报 0.47，文中另与[早期 pKi 估计 0.54](https://doi.org/10.1021/jm300131x)比较。表 3 中 ΔpKi 的拟合值恰好也是 0.68，按显示精度除以 √2 得 0.48，与正文略有差别。两者均保留出处。这些数均不能直接作为 CASF2016 两两重复差 RMSE。原始核对表作为历史记录保留，以合并表中的修订为准。

## 下一步已实测的部分

[H014](../H014-replicate-generalization/README.md)单独固定测试对象、标签预算和预测方法，实测训练重叠、增加覆盖和重复读数的影响。它采用不同的数据和 MSE 设计，不补填这 37 条阶梯的缺项。

## 复查

在仓库根目录运行。前三条可以用 Python 标准库离线复算，随后两条核对原文和源表。原文未缓存时给 `verify_sources.py` 增加 `--download`。CASF 工作簿的下载链接和单元格对应关系见[原文复核](source_review.md)。最后一条重画图，需要 Matplotlib 和中文字体。

```powershell
python -B -X utf8 propositions/H013-layer-separation/merge.py propositions/H013-layer-separation/data/collected --check
python -B -X utf8 propositions/H013-layer-separation/analyze.py --check
python -B -X utf8 propositions/H013-layer-separation/verify_casf.py --check
python -B -X utf8 propositions/H013-layer-separation/verify_sources.py --source data/raw/tier1_fulltext/H013 --peer data/raw/tier1_fulltext/H013-peer
python -B -X utf8 propositions/H013-layer-separation/verify_casf.py --source data/raw/tier1_fulltext/H013-peer --check
python -B -X utf8 propositions/H013-layer-separation/plot.py
```

去掉合并与分析命令的 `--check` 可重建合并表和报告。保留的 AI 核对记录不能替代人工审阅。
