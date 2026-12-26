# H012 数据、取样与来源

[研究说明](../README.md) · [筛查记录](../results/screening.md) · [证据表](../results/report.md) · [脚本](../analyze.py)

资料核查日为 2026 年 12 月 26 日。研究对象为 [Claude Conjectures 的公开条目](https://conjectures.claude.com/search)，资料独立于 Tier 1 与 Tier 2。尚未完成人工二次复核。

## 抽取范围

- [catalog.csv](catalog.csv) 保留无筛选时各页链接编号及页内次序。页面共 14 页，前 13 页每页 20 条，末页 10 条。编号取链接末尾数字。目录展现次序及章节罗马编号会改变选样，因此选用链接编号顺序。
- [screening.csv](screening.csv) 按相同处理理由合并填写编号。主规则取自 [H010](../../H010-rechecking-evidence/README.md)，连续取前五项明确质疑可定位的旧注释、样本标签或记录遗漏者。执行中决定将旧论文对具体条目的分类也算作旧注释，因而第 108 号纳入。若只认有数据库编号的条目，需要另做筛查，不能声称本组是该更窄定义下的前五项。
- 先看标题、意义、摘要、公开证据标题，用注释、非编码、错标、遗漏、旧报道等词辅助定位，再就疑似冲突查原条目支持与局限。梳理编号顺序和逐项判断由单次审阅完成。没有对未入选者的全部隐藏段落做同等深度的通读。第五项包含一条在展开补充说明时才明确的排除记录。这是探索性试筛，不能保证查全。
- 只有通常认识被挑战、既有材料仅作支持、软件之间意见不同、旧统计与新统计考察的对象不同，均不足以纳入。第 63 号为注释工具分歧，第 75 号为不同来源的图谱分歧，第 119 号是观察尺度变化。
- [claims.csv](claims.csv) 的一行对应一句主张。支持和反向证据按该句记录。内部支持只说明原作者的分析中出现支持性观察。留出样本支持限原文明确标示的盲测。反向证据不等于证明相反主张。未取得独立检验结果时保留未决，不将缺测计为零效应。
- [supported.csv](supported.csv) 来自[按官网状态筛选](https://conjectures.claude.com/search?tag=Supported+findings)。只读 31 至 34 号各自的 Experimental evidence 与展开的 Limitations。它们属于同一批已筛查条目，未加入五条主样本。这组为事后补查，检测由 Anthropic 报告，结果不外推。
- [searches.csv](searches.csv) 保留当日 Europe PMC 的五条定向补查检索式与命中数。五个窄检索均未返回记录。没有按日期限制，也没有穷举别名、跨语种、预印本、未发表验证或不同索引。零命中只表示本轮未找到，不能解释为验证失败或无人研究。

## 公开数字与定位

五个主要条目和另查的四个已有实验支持的条目，页面均标为 2026 年 12 月 17 日第 1 版。访问日记录的当前状态可能更新。以下字段采取网页短释和计数，未保存网站全文。

| 条目 | 核对位置 | 当前文件如何使用 |
| --- | --- | --- |
| [1](https://conjectures.claude.com/genome-gazing/1) | Summary、剪接证据局限、终止密码子对照、[参考文献 9](https://doi.org/10.1073/pnas.2536061123) | 旧模型定性按条目转述。打乱对照取原文期望，不自行模拟 |
| [22](https://conjectures.claude.com/genome-gazing/22) | 图 3a、3b，第二组支持证据的限制说明，RefSeq 覆盖及细胞类型预测 | [shark.csv](shark.csv) 仅录图 3a 举例的三组 TPM。每行取候选量除以两类之和，不跨样本合并。格陵兰鲨约 97% 为原文另报。扩充分母时低于半数的物种以及细胞类型预测另列在 [contrasts.csv](contrasts.csv) |
| [25](https://conjectures.claude.com/genome-gazing/25) | 大鼠神经元足迹、单峰排除对照、灵长类复核 | contrasts 中 rounded_percent 的 100 只表明单位为百分数。足迹数另列，不能由取整比例倒推精确个数 |
| [108](https://conjectures.claude.com/genome-gazing/108) | Summary 首段、图 1、[参考文献 2](https://doi.org/10.1038/s41586-020-2007-4) | 原先三例的描述依据本条目。旧文核对到书目层面，未调取逐样本补档 |
| [122](https://conjectures.claude.com/genome-gazing/122) | 首次搜索中的组装数及展开说明中 GCA_044327215.1 的排除理由 | contrasts 将排除后 0/29 与唯一被排除的检出者 1/1 分列。二者相加是按原登记纳回的本项目推算。未混入后续其他搜索 |
| [119，排除例](https://conjectures.claude.com/genome-gazing/119) | Summary 和[原文图 2a 附近](https://doi.org/10.1093/molbev/msaf176) | 对照观察尺度，不将同源重分析计为外部复验 |

## 本地核查范围

原文与登记 JSON 仅保存在忽略目录 `data/raw/tier1_fulltext/H012/`。使用 `--source` 时按 [analyze.py](../analyze.py) 中固定的 SHA-256 和字段核查，登记数据更新后应先检查版本差异。

| 文件 | 来源与用途 |
| --- | --- |
| linc03112.json | [NCBI Gene 元数据](https://api.ncbi.nlm.nih.gov/datasets/v2/gene/symbol/LINC03112/taxon/9606/dataset_report)，核对 101928092、LINC03112、ncRNA |
| anemone.json | [NCBI 组装元数据](https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/GCA_044327215.1/dataset_report)，核对物种名与 BioSample SAMN42720082。登记只证明档案怎么记 |
| PMC7162821.1.xml | [第 108 号引用的旧文](https://pmc.ncbi.nlm.nih.gov/articles/PMC7162821/)，核对 DOI |
| PMC12344493.1.xml | [第 119 号引用的旧文](https://pmc.ncbi.nlm.nih.gov/articles/PMC12344493/)，核对 DOI 和双碱基比较的正文 |

脚本核查集合、筛查连续性、计数、来源文件和生成结果，不会发起网站请求。语义分类和官网数字转录仍需读者按上表回查。
