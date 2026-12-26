# H010 数据出处与复算口径

本次定向选取有复核分母的重新注释研究和有外部关联评估的样本纠错研究。2026 年 12 月 26 日由 AI 比对公开全文、表格与 XML。原论文作者进行了样本复核，本项目复算了公开计数，尚待项目成员人工读表。两篇作为命题附件保存，不改变原有两层文献池。

| 文件 | 论文和位置 | 字段与复算 |
| --- | --- | --- |
| [review.csv](review.csv) | [Bachler 等，BMC Genomics 26, 630](https://doi.org/10.1186/s12864-025-11765-w)，第 3 页结果与图 1A，表 1 及第 9–10 页 | 单位为可疑基因注释。主分析总数由 605、101、107 相加。胡萝卜子集未决 3 条，另一份注释的吻合数只以作者支持纠错的 35 条为分母。空字段表示未报告整组的交叉核查计数 |
| [overlap.csv](overlap.csv) | 同文第 10 页表 2，早期清单来自 [Mantica 等](https://doi.org/10.1038/s41559-024-02398-5) | 逐列保留原表物种简码，包括 Aea。两份清单、交集和本流程独有数均由本篇比较结果提供。只在同一组装与注释版本可得时比较。未重建早期清单 |
| [associations.csv](associations.csv) | [Jiang 等，PLOS Computational Biology](https://doi.org/10.1371/journal.pcbi.1007522)，第 10 页表 2、表下注和相邻结果段落 | n 是样本量，before/after 是关联数。每个组合记录两个 FDR 阈值。gained/discarded 为新增和消失数，π₁ 为 GTEx 外部支持的估计。原表短横线转成空字段。排除合计行，避免把重叠比较当成互斥样本 |

## 固定版本

公开文件留在本机已忽略的 `data/raw/tier1_fulltext/H010/`。原始 XML 的 SHA-256 固定在[脚本](../analyze.py)中。脚本按原文结构提取 Bachler 正文三项计数、表 1 与表 2 及 Jiang 表 2 的平台分行，核对关联数的增减和原始计数。不带 `--check` 时重建[派生表](../results/counts.md)。

| 短名 | 公开全文 | PDF SHA-256 |
| --- | --- | --- |
| bachler | [PMC12220653.1 XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC12220653.1/PMC12220653.1.xml) · [PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC12220653.1/PMC12220653.1.pdf) | `e31fb349018333572bcc57ff533886581d3e0d289ae84355fe6e146388d4d858` |
| drams | [PMC7179940.1 XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC7179940.1/PMC7179940.1.xml) · [PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC7179940.1/PMC7179940.1.pdf) | `80accd6581d5454912db69abbc2d35504ee6d21cec45cf42cc162d924a16a943` |
