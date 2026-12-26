# 版本、更正与全文可得性

核查日期为 2026 年 12 月 26 日。范围为[核心表](../../data/tier1/tier1_extraction.csv)和[宽覆盖表](../../data/tier2/tier2_metadata.csv)中的三组冲突、唯一的撤稿标记及两条全文待补记录。下列为来源核对和字段修改建议，未改两张原表，未将这次 AI 核对计入人工或双路复核。已发表状态、实际抽取版本与全文可得性分别记录。

## P135 的撤稿标记需要另行核实

[OpenAlex W4402878363](https://api.openalex.org/works/W4402878363) 的 is_retracted 和 is_pulled 均为真。项目的 Retraction Watch 底表按原文 DOI 匹配为零条。[Crossref 元数据](https://api.crossref.org/works/10.1016/j.heliyon.2024.e38620)本轮未见关联撤稿信息，[Europe PMC](https://europepmc.org/article/MED/39640756) 列出的类型是研究论文和期刊文章，未见撤稿关联。该文章本身研究撤稿现象，标题中的 Retracted 不足以判断其自身状态。

保留原始接口标记。现有资料只支持“190 条记录中 1 条被 OpenAlex 标记”，尚未据撤稿公告确认这一条，也不能因其他来源没有匹配就改成正常。它没有晋级核心表，引用其研究结果前应补查出版方的正式通知。

## 三组跨表差异

| 核心表 / 宽覆盖表 | 直接证据 | 建议如何处理 |
| --- | --- | --- |
| T007 / P009 | [Nature 原文](https://www.nature.com/articles/s41586-024-07566-y)记录 2025 年 3 月 21 日的[作者更正](https://www.nature.com/articles/s41586-025-08905-3)，更正理论假设中的参数符号。可交叉核对 [PubMed 更正记录](https://pubmed.ncbi.nlm.nih.gov/40119162/)。本地 S008 第 759 页版权行已注明 2025 年修订。 | 保留原文 DOI 和 2024 年出版年份。T007 的 `corrected` 有依据，建议 P009 的 `verification_status` 从 `active` 改为 `corrected`，另记通知 DOI 和日期。保留外部接口返回的未撤稿标志。更正通知未列出指标重算。 |
| T013 / P021 | 本地 S021 首页标明 [arXiv 2507.16280v1](https://arxiv.org/abs/2507.16280v1)，2025 年 7 月 22 日，题名后半为 *on the Frontiers of Scientific Inquiry*。[COLM 2026 会议记录](https://openreview.net/forum?id=WjI81lzWwf)以 *on Open-ended AI Research Tasks* 结尾。[Crossref](https://api.crossref.org/works/10.52202/087202-0026) 登记会议论文 DOI 为 `10.52202/087202-0026`，页码 652–694。 | P021 保留 2026 年、会议题名、会议 DOI 与 `peer_reviewed`，建议 URL 指向会议记录。T013 当前数值仅对应 2025 年 v1，暂保留 `preprint`，同步版本年、题名和 v1 URL，预印本标识可查 [DataCite](https://api.datacite.org/dois/10.48550/arxiv.2507.16280)。另存正式版 DOI 关联。待核会议版对应结果后，再将正文锚点转至会议版。 |
| T021 / P019 | 本地 S019 第 1 页注明 NIPS 2017，[论文集](https://proceedings.neurips.cc/paper_files/paper/2017/hash/7cce53cf90577442771720a370c3c723-Abstract.html)列出题名及四名作者。[DataCite](https://api.datacite.org/dois/10.48550/arxiv.1703.00593) 登记的 `10.48550/arXiv.1703.00593` 指向 [arXiv](https://arxiv.org/abs/1703.00593)。 | 两表均可保留 2017 年及 `peer_reviewed`。会议主记录沿用官方 URL，在核到会议版 DOI 前按各表规范留缺并标 `url_manual_check`。P019 的预印本 DOI 与对应接口状态另存，不能据此声称核验了会议版。 |

相同工作在晋级与证据计数时各算一次。精确版本决定可引用的数字、图表号和页码。将状态迁移到修订表时保留原抓取日期及来源，并另外记录本轮复核日期。

## 两条全文待补记录

### T048 / P034 已取得可核对的作者公开文本

[期刊 DOI](https://doi.org/10.1007/s11948-021-00314-9) 与 [PubMed 摘要](https://pubmed.ncbi.nlm.nih.gov/34189653/) 可确认文献身份和合并估计。[OpenAlex 记录](https://api.openalex.org/works/https://doi.org/10.1007/s11948-021-00314-9)未列开放全文，但可公开阅读 [Yu Xie 于 2021 年 8 月 12 日上传的作者副本](https://www.researchgate.net/publication/352834097_Prevalence_of_Research_Misconduct_and_Questionable_Research_Practices_A_Systematic_Review_and_Meta-Analysis)。本次查看了该副本的方法和结果段及表格，未归档全文，也未认定存在开放再分发许可。

第 6 页筛选流程及结果段报告纳入 42 篇论文、23,228 名研究者、571 项分析记录。作者将同一研究不同项目的估计分别纳入，样本可以重复贡献。四类合并结果的统计单位如下。

| 类别 | 合并比例及 95% 区间 | 表中 k | 核对位置 |
| --- | --- | ---: | --- |
| 自报实施科研不端 | 2.9%（2.1%–3.8%） | 84 | 第 8 页表 2，Total |
| 自报实施可疑研究实践 | 12.5%（10.5%–14.7%） | 229 | 第 8 页表 2，Total |
| 目击他人科研不端 | 15.5%（12.4%–19.2%） | 83 | 第 10 页表 4，Total |
| 知悉他人可疑研究实践 | 39.7%（35.6%–44.0%） | 175 | 第 10 页表 4，Total |

四个 k 合计 571，均为分析记录数。不能当成独立论文数或人数，也不能将四项比例分别乘以 23,228 回推人头数。建议将上述单位和位置补入 T048 的 `denominator_and_sample` 与 `anchor_location`，保留原有合并值。待人工核对后再更新 `qc_status`。原先获取全文受阻的历史日志仍需保留。

### T049 / P022 仍限书目信息

[PubMed](https://pubmed.ncbi.nlm.nih.gov/860134/) 可核对 1977 年 6 月 10 日、Science 196(4295)、1161–1166 页和 [DOI](https://doi.org/10.1126/science.860134)，记录无摘要。[OpenAlex](https://api.openalex.org/works/https://doi.org/10.1126/science.860134) 未列开放全文。本次未在上述渠道取得可核对的正文，无法确认具体引语页码。现有枚举中的 `paywall_abstract_only` 对该条过宽，应另注“仅元数据”，禁止把题名、引文量或后人转述当作全文核验。此结论仅描述核查渠道，不排除其他合法馆藏。
