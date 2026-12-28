# H029 数据、口径与复算

核查日 2026-12-28。项目新增统计只与本批档案对应。公开原文、复算及事后判读分列，不改正式池或人工核验标记。[研究结论](../README.md) · [分析方案](../protocol.md) · [AFK 发布范围](../availability.md)

## 原件与口径

[清单](sources.csv)的 file 相对本项目本地缓存 `data/raw/tier1_fulltext/`。每项记录 URL、保存字节范围、长度和 SHA-256，包含沿用 H028 的两件原件。只保留派生表和定位信息到版本库。快照中的 latest、搜索返回页和接口会更新，重取时请核对校验值。原始评分和由其导出的注释按 Google DeepMind、EMBL-EBI 的 [AlphaFold Kinome 许可](https://ftp.ebi.ac.uk/pub/databases/alphafold/annotations/AlphaFold_Kinome/LICENSE.md)使用，适用 CC BY-NC 4.0。下表的重新分组、排名和证据判读由本项目完成。

| 输入 | 本次读取范围及用途 |
| --- | --- |
| [DeepMind 论文](https://www.biorxiv.org/content/10.64898/2026.12.10.772706v1.full)、[H028 数量](../../H028-conditions/data/negative_counts.csv)、[图 2c 估读](../../H028-conditions/results/kinome_ablations.csv) | 第 13 页的两组计数和第 5 页的消融。保留 H028 的图形估读误差。只检验计数守恒与相容区间。 |
| [AFDB 原始目录](https://ftp.ebi.ac.uk/pub/databases/alphafold/annotations/AlphaFold_Kinome/) | afk_1，UniProt 2025_03。六份元数据全表，六份预测文件各取开头 256 KiB，只用完整行。另读人类文件完整 1,587,501,608 字节，逐位点检查所有 372 个键。[文件](release.csv) · [字段](fields.csv) · [人类覆盖](coverage.csv) |
| [OmniPath 目录及当前文件时间](https://archive.omnipathdb.org/) | 旧件 [20230405-20250813](https://archive.omnipathdb.org/omnipath_webservice_enz_sub__20230405-20250813.tsv.xz)，新件 [latest](https://archive.omnipathdb.org/omnipath_webservice_enz_sub__latest.tsv.gz) 在本次目录标为 2025-08-13。以文件版本划分，无法知道每行被整理的日期。 |
| [Wang 等 GPS 5.0](https://pmc.ncbi.nlm.nih.gov/articles/PMC7393560/)、[Chen 等 GPS 6.0](https://pmc.ncbi.nlm.nih.gov/articles/PMC10320111/) | 5.0 的表 S4 共 23,195 行，有激酶编号。6.0 表 S5 共 30,369 行，按名称标记激酶。两篇同名 S4 用途不同。6.0 表 S4 是时间测试资料。 |
| Europe PMC 及原始研究 | refs0–2 三个检索返回涵盖 108 个 PMID。用首次发表日期，按一条增录的最早所列日期分组。无 PMID 留空。[编号、日期、DOI](citations.csv) · [原文分级](review.csv) |

## 两版对齐

只取 ncbi_tax_id=9606、modification=phosphorylation、残基为 S 或 T 的行。键由底物 UniProt 号、原坐标和残基组成，配对另加激酶 UniProt 号。只取 isoforms 原字段严格等于 1 的记录。未去掉异构体后缀、未平移位置、未从多个可能异构体中选择。坐标相同仍可能有跨版本变化，旧表不提供可与 AFDB 对照的序列校验值。

1. [取样过程](flow.csv)从旧版 34,461 行和新版 37,612 行开始。限 AFDB 人类面板与上述异构体条件，各有 8,048、8,165 个位置，交集 7,905 个。旧版若该位置另有面板外酶或其他异构体行，整处剔除，防止错误认定家族外关系。旧版可用 6,790 个，取共同部分得 6,675 个。
2. 在每个位置按旧表全部已知激酶分层。有旧激酶属于同一家族就归同家族，否则有同组归同组异家族，否则归异组。采用 AFDB 元数据中的组和家族，未假设与作者抽样器的版本相同。全体组合 6,675 × 372 扣除 11,518 个已知配对，余 2,471,582。[分母](pools.csv)按新版是否保留全部旧配对分开。另有 53 处在新版缺少至少一个旧配对。去掉这 53 处是敏感性分析。
3. [changes.csv](changes.csv)给出 179 条新版增加的配对。本地编号按底物、字符串坐标、残基和激酶排序生成，不是原始行号。old 为旧表同位置全部面板内激酶，signor 表示来源字段含独立词 SIGNOR。其他来源可能重叠。gps5_pair 要求人类标记与两端编号完全相同，gps6_names 仅列相同位置下的名称，未用符号差异认定缺席。
4. 19 条有 SIGNOR 来源的跨家族增录来自 16 篇原文。见 [review.csv](review.csv)。9 条共 8 篇可读全文，10 条共 8 篇只读到摘要。direct 要求原作者报告相应酶的直接体外证据并指向单一位置。partial 包括细胞依赖或多个位置合并的直接实验。unresolved 包括摘要不足、编号未对齐或激酶归属不清。均不据此认定显式阴性。A007 因路径归因疑点额外挑选，单列为 upstream。原件来自 Europe PMC 或 NCBI BioC。图号为原作者定位，没有重新分析原始成像数据。
5. 勘误另按原刊追查。[A178 更正](https://doi.org/10.1002/advs.202202572)是作者姓名。[A161 更正](https://doi.org/10.3390/cancers18081274)提及 S2G、S4J/L 和 4J/L，未列 4A。[A151、A152 勘误](https://doi.org/10.1016/j.devcel.2007.05.013)核到 DOI 关系，未取得正文，两条保留未决。只对这个子集做了该项追踪。
6. 对两条仅列较晚引文的配对，在 Europe PMC 检索 2023-04-05 之前题名和摘要的酶名、底物名或位置组合。early1 返回一篇综述，early2 返回零篇，未核实更早的同一直接作用报告。检索式见清单。名称、索引范围与日期限制不支持首次发现的主张。

## GPS 时间表的额外核查

[GPS 6.0 原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC10320111/)方法将 326 条 CDK 或 MAPK 关系用作时间测试，其余 30,043 条为基准。按原表顺序，S4 的激酶名、底物、位置和残基逐项等于 S5 末尾 326 行。用这个对应补 S4 缺的物种字段，再在前 30,043 行按物种标记、底物、位置、残基查同位点。**326 行都能找到同位点。** 这里物种是原表标注，不另外断言两端蛋白均属于该物种。

标记 Homo sapiens 的 262 行中，2 行只标家族，其余 **260 行在 239 个位置**。按字面名称可在前段找到同一配对的为 0 行。根据 [UniProt 人类条目](https://www.uniprot.org/) 的别名和蛋白命名，将 CDC2 对 CDK1、CRK7 对 CDK12，并将 p38a、b、g、d 依次按 alpha、beta、gamma、delta 对 MAPK14、11、12、13。处理后 260 行都能对应，254 行的来源字符串也相同。只用 CDC2 和 CRK7 两种明列基因别名，也有 184 行。举例，表 S5 第 14,733 和 30,047 行分别用 CDK12 与 CRK7 标同一个位置。其余标记非人类的 64 行只做同样的字符串替换，未验证跨物种基因映射。[位置和行号](gps_audit.csv) · [按别名汇总](../results/gps.csv)

S4 与尾段匹配的是附件顺序。在 S5 中两条家族级记录还可按相同键找到前段重复行。上述核对揭示附件中名称对应的问题，不证明时间测试实际训练时未去重，也不证明 AFK 采用相同分割、使用这些条目或发生泄漏。AFK 另有位点与近同源排除说明。

## 排名和互换

[rank_inputs.csv](rank_inputs.csv)以 changes 的 id 对应 86 条跨家族配对。rank 是校准概率不低于本项的全体激酶数，best_rank 是严格高于本项的数量加一。old_ranks 与 old 编号顺序相同。category_rank 限同一位置的同类组合，category_fraction 是击败同类其他项的比例，平手计半。接口低精度分数只用于核对并列范围，例如 A079 的接口分数有第 89 至 372 名的并列可能，原始下载表为 134。接口 [8 条返回 404](unavailable.csv) 的位置，在完整 FTP 文件中也无该键。没有强行把记录移到附近位点。

alternatives 记录每条配对与可换入的另一个增录激酶在本位点的比较。末字符 W、T、L 分别代表原配对分数更高、相同、更低。要求不同底物、不同激酶、原类别保持且新版在该处所有人类 S/T 注释中都没有换入项。两端均合格才使用。交换保留两种激酶和两个底物各自的出现数。每次交换产生两次比较，swap_pct 按比较等权，record_pct 先在每条有可比对象的增录内平均再按记录等权。组内分析重新限制搭档。敏感性每次去掉一个激酶或底物的全部记录，重新计算两端可换性。所有比例是描述统计。

## 在项目根目录复现

```powershell
python -B -X utf8 propositions/H029-kinome-negatives/analyze.py --check
python -B -X utf8 -m unittest discover -s tests -p test_kinome_negatives.py
python -B -X utf8 propositions/H029-kinome-negatives/extract.py --check
python -B -X utf8 propositions/H029-kinome-negatives/figure.py
```

前两行离线使用入库的小表。第三行需要本地原件，Python 3.11 及以上，校验清单并从原件重建九张派生输入表。清单中的非结构化原文只校验字节，证据分级须人工回看。去掉 --check 会改写对应的表。第四行可选，需 Pillow 和微软雅黑，在其他环境可通过 H029_FONT、H029_BOLD 指定中文字体。
