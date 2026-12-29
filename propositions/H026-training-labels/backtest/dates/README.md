# 这场回测早于什么？

[返回 H026 回测](../README.md)

**能核实较早公开的资料和较晚公开的名单，无法建立采样先后或发现优先权。** [Ensinck 等](https://elifesciences.org/articles/87860)图 2D 的 32 条 GEO 记录在 2023 年 6 月 15 日公开。能定位到完整 2,349 项酵母名单的最早出版记录是 [Shachar 等刊本](https://doi.org/10.1186/s13059-024-03182-1)及其 2024 年 2 月 15 日的 PMC 公开记录。此前已有会议摘要和数据提交。今天核对的是各库现存文件，未取得 2024 年 2 月 15 日当天的独立下载快照。

这限制了[第三问](../../../../docs/RESEARCH_QUESTIONS.md#第三问)能主张的预测范围。可比较公开时间较早的统计量能否排出较晚名单中的记录，无法声称在他人观察之前预测到了结果。[第四问](../../../../docs/RESEARCH_QUESTIONS.md#第四问)仍缺触发修订的证据。

## 公开记录与复算

| 日期 | 可核对的事件 | 解释范围 |
| --- | --- | --- |
| 2023-02-08 | [GSE224836](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE224836) 提交 | [上轮图 2D 配对](../../legacy/samples/pairs.csv)的 32 条 GSM 提交日一致。 |
| 2023-03-07 | [ECFG16 会议日程](https://ecfgs.org/wp-content/uploads/2023/06/abstractbook_6.3.pdf#page=45)和[同册摘要](https://ecfgs.org/wp-content/uploads/2023/06/abstractbook_6.3.pdf#page=139)，CS4.3.1，纸页 89、276–277 | Shachar 和 Schwartz 的相关报告已描述主要发现，未列逐项表。此为日程日期，无法据此断定文件首次上网时间或现场展示了哪些内容。 |
| 2023-05-12 | [GSE232450](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE232450) 系列及 144 条 GSM 提交 | [文件索引](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE232nnn/GSE232450/suppl/filelist.txt)的 144 份成品时间也在当天。这里的 144 条记录涵盖多项研究材料，与回测的 144 个旧位置只是数字相同。 |
| 2023-05-14 | 刊本补件 3 工作簿的创建日期 | 文件属性可沿用，不能确定逐行内容何时完成或对外可见。 |
| 2023-06-15 | GSE224836 及图 2D 的 32 条记录公开 | 可以把覆盖成品用于按公开时间的历史回测。不得把 2 月提交日当作公开日。 |
| 2023-07-20、07-25 | Shachar 等收稿，五天后 Ensinck 等刊本上线 | 2023 年这部分观测作为公开材料可用时，后续研究已经开展。 |
| 2024-01-24、01-26 | GSE232450 及 144 条 GSM 公开，随后 [ENA](https://www.ebi.ac.uk/ena/browser/view/PRJNA972002) 的 144 个运行记录公开 | GEO 索引只列 RDS 及总归档，未见单列 S3。按 BioSample 对应 ENA 后，144 条采样日期均为 `missing`。S3 工作簿最后修改日期为 1 月 26 日。 |
| 2024-01-28 | [Zenodo 存档](https://doi.org/10.5281/zenodo.10577661) | 该版 100 个文件名未列独立 xlsx。未解包内部压缩档，不能排除内含别版表格。 |
| 2024-02-04、02-15 | [期刊接收与公开](https://pubmed.ncbi.nlm.nih.gov/38360609/) | PubMed 的 PMC 公开日期和期刊电子版日期相同。PMC XML 将工作簿列为补件 3。 |
| 2024-08-14 | [Figshare 第 1 版](https://doi.org/10.6084/m9.figshare.26681182.v1) | Figshare 的发布日较晚，元数据另列 2 月 15 日为刊本日期。 |

**名单一致性。** 对比 [PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC10870504/)、[Europe PMC](https://europepmc.org/articles/PMC10870504) 和 Figshare 当前留存的补件 3，三个工作簿 SHA-256 完全一致。第二张工作表的方向、染色体、位置三列联合去重后仍为 2,349 项。三库保存的是同一份表，无法算作三份独立验证。

**记录与作者。** GSE232450 中有 36 条标题对应论文中酵母主比较的 6 组、每组 3 个重复、每重复 2 个分量。整个系列的 144 个 BioSample 编号与 Ensinck 图 2D 的 32 个编号无交集。两篇文章共署名 Schraga Schwartz。编号不同不保证样本、测量偏差或研究判断独立。

## 追查更早版本

[检索快照与原件指纹](sources.csv)记录了以下范围。查询结果可能更新，此处仅描述留存的返回内容。

- 用刊本 DOI 在 [bioRxiv 的发表关联接口](https://api.biorxiv.org/pubs/biorxiv/10.1186/s13059-024-03182-1)未找到对应预印本。Europe PMC 搜刊本题名前段只命中刊本，改用会议题名前段没有命中。
- Europe PMC 按 Shachar R 检索预印本有 3 条。将 Shachar R 与 Schwartz S 联署限定在 2010 年至 2024 年 2 月 14 日，另得 3 条记录。两次均未见对应名单。按会议题名查 Crossref 截至该日的 posted-content，返回前 8 条均无姓氏 Shachar。
- 刊本补件 5 的审稿历史正文未检出 `Table S3`、`2349`、`2,349`、`GSE232450` 或 `bioRxiv`。该核对未覆盖原投稿包、未公开往来及其他题名下的全部档案。

## 核查

第一条检查清单和三份工作簿指纹。第二条另需 PyMuPDF，用本地缓存核对日期、样本编号、原件、检索结果和表内唯一性。路径从 `data/raw/tier1_fulltext` 起算，既有原件沿用 [H024 清单](../../../H024-later-evidence/data/sources.csv)和 [H026 清单](../../legacy/sources.csv)。Europe PMC 的网址片段标识附件压缩包内的成员，只校验该工作簿。核查只用成品记录和附件，不运行外部程序或读取原始测序数据。

~~~powershell
python -B -X utf8 propositions/H026-training-labels/backtest/dates/check.py --check
python -B -X utf8 propositions/H026-training-labels/backtest/dates/check.py --check --verify-local
~~~
