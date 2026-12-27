# H013 主比较的原文复核

核对范围是合并表中满足主比较条件的 8 条阶梯，按编号计。涉及两篇论文，`protein-6` 与 `drug-1` 重复引用同一组 Pafnucy 实验。不同任务、方法和指标还可能复用对象。这里记录 AI 对公开原文和附件的复核，未计作独立人工审阅。

## 五条病理比较

[Howard 等，2021](https://doi.org/10.1038/s41467-021-24698-1) · [开放全文 XML](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC8292530/fullTextXML)

图 5c 与方法说明了分折规则。标准方案按结局分层，允许同一站点出现在不同折中。保留站点的方案把同一站点的样本分到同一折。图 6a 为基线条件，无染色归一化或颜色增强。两侧均用 ImageNet 预训练的 Xception，报告三折 AUROC 的均值。下表的 n 沿用正文各任务样本量。

| 阶梯 | TCGA 队列及任务 | n | 标准 | 站点分折 | 标准减站点 | 图 6 附近正文定位 |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| preclinical-4 | BRCA 基因组祖先 | 905 | 0.798 | 0.507 | 0.291 | demographic features |
| preclinical-5 | LUSC 三年无进展生存 | 227 | 0.589 | 0.485 | 0.104 | demographic features |
| preclinical-6 | LUSC 的 ALK 融合 | 270 | 0.678 | 0.404 | 0.274 | genetic driver mutations |
| preclinical-7 | HNSC 的 RHOA 突变 | 443 | 0.733 | 0.470 | 0.263 | genetic driver mutations |
| preclinical-8 | COADREAD 黏液性组织学类型 | 578 | 0.788 | 0.712 | 0.076 | standard histologic features |

论文报告 58 项特征的平均下降为 0.069，范围 −0.042 至 0.291。标准方案可预测的 56 项中，51 项 AUROC 下降，20 项在站点分折后不再显著可预测。上表选例不能替代这两个分母。更改分折还会改变训练与验证集的分布，分数差不能全归因于站点泄漏。本次按原文结果段、图注与方法核对，未从补充表重建全部 58 项。

## 三条亲和力比较

[Graber 等，2025](https://doi.org/10.1038/s42256-025-01124-5) · [开放全文 XML](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12552120/fullTextXML) · [复算表](results/casf.md)

`protein-6` 与 `drug-1` 的 Pafnucy 均用图 3a、b 同一口径。表 1 的 1.046 对应先集成预测，清理后的 1.4836 来自逐次 RMSE 均值。两者不能直接配对。改用原始的 1.1280 后，增量为 0.3556。`drug-1` 的复合物检索 RMSE 由 1.517 升至 1.648，`drug-2` 对应 Pearson r 从 0.715878 降至 0.653139。这两项来自同一组预测。

原始训练集经初步质控保留 18,623 个复合物。按论文方法，先排除 711 个可能与测试集重叠的复合物，再去掉 1,451 个训练内冗余，得到 16,461 个。论文另给出仅执行第一步的 GEMS 结果。所核对的对照中未见等量随机删除组，三种训练条件下 GEMS 配置编号也有变化。GEMS 仅作并列描述。GenScore 的分数按文中线性回归换算至 pK，随机分折也与另两种模型未完全对齐。

### 四份附件的定位

以下编号取文件名中的 MOESM 序号。可将各链接另存到仓库根目录下的 `data/raw/tier1_fulltext/H013-peer/`，保留原文件名。脚本先检查 SHA-256。本仓库仅留汇总指标，未归档全文和逐对象数据。

| 源表 | 取数位置与核对方式 |
| --- | --- |
| [附件 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC12552120.1/42256_2025_1124_MOESM3_ESM.xlsx) | `Figure 3ab` 工作表原始行 3–5，清理行 9–11，依次为 GEMS、Pafnucy、GenScore。H:L 和 V:Z 分别为五次 Pearson r 和 RMSE，核对 N 与 AB 的均值。图 3c、d 按对象集成预测 |
| [附件 9](https://pmc-oa-opendata.s3.amazonaws.com/PMC12552120.1/42256_2025_1124_MOESM9_ESM.xlsx) | `Sheet1` 第 5–289 行，A 列为 285 个不同对象，B 为实测。D/E 为原始与清理后复合物检索，F/G 为配体检索。I:M 为 Pafnucy 原始五组预测，N 为逐对象均值。重算各列指标并对照第 290–291 行，另将 I:M 与图 3 的五次得分核对 |
| [附件 4](https://pmc-oa-opendata.s3.amazonaws.com/PMC12552120.1/42256_2025_1124_MOESM4_ESM.xlsx) | `GEMS Models` 工作表中图 5 的 CASF2016 指标，AT 为全体 r，AU/AW 为全体与低相似子集 RMSE，BB/BH 为各组均值 |
| [附件 6](https://pmc-oa-opendata.s3.amazonaws.com/PMC12552120.1/42256_2025_1124_MOESM6_ESM.xlsx) | 同名工作表中扩展数据图 2 的 CASF2013 指标，BK 为全体 r，BL/BN 为两组 RMSE，BS/BY 为各组均值。附件 4、6 的同名表读数一致，只计一次 |

两份 GEMS 表中，原始、只去训练测试重叠、完整 CleanSplit 分别取第 30–34、83–87、69–73 行。B、C 列给出配置与种子。低相似子集按原文阈值在过滤前就没有相似的训练对象。全体与子集直接来自表中，其余对象的误差由每次运行的平方误差反推，假设与舍入范围见[复算表](results/casf.md)。

### 复算

在仓库根目录运行，使用 Python 3.10 或更新版本的标准库。

```powershell
python -B -X utf8 propositions/H013-layer-separation/verify_casf.py --check
python -B -X utf8 propositions/H013-layer-separation/verify_casf.py --source data/raw/tier1_fulltext/H013-peer --check
```

第一条从 [65 条汇总记录](data/casf_runs.csv) 验算附表，不能代替原始附件核对。第二条另读四个工作簿并检查汇总记录。去掉 `--check` 后，离线模式重建附表，指定源目录时还会重建 CSV。CSV 的 `run` 在图 3 为分折序号，在图 5 与扩展数据图 2 为随机种子。附件 9 的 `pooled` 表示用一列逐对象预测计算的总体指标。
