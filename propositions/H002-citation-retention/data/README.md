# H002 数据出处与字段

2026 年 12 月 27 日取自 [OpenAlex](https://api.openalex.org/works) 公开接口。撤稿信息来自本机[撤稿底表](../../../data/external/README.md)，SHA-256 与[引文审计](../../../docs/audit/citations.md)所记相同。选取规则见 [protocol.md](../protocol.md)。

| 文件 | 每行是什么 | 说明 |
| --- | --- | --- |
| [cases.csv](cases.csv) | 一篇已撤稿候选论文 | `published`、`retracted` 为底表的发表年和撤稿年，`c2017` 至 `c2026` 为当年被引次数，`cited_by` 为总被引。`openalex_year` 是接口给出的发表年 |
| [exclusions.csv](exclusions.csv) | 一篇剔除的撤稿论文 | 剔除依据是题目。DOI 以 `10.1155/` 开头的 Hindawi 论文由脚本另行排除 |
| [retraction_flags.csv](retraction_flags.csv) | 一篇符合分析条件的撤稿候选 | 31 篇 AI 和 1,067 篇肿瘤论文。按原始 DOI 去重，日期来自 RetractionDate。两个 0/1 值为同一 Reason 列包含 Rogue Editor 和 Compromised Peer Review 的标记 |
| [sources.csv](sources.csv) | 一篇需要对照的撤稿论文 | 期刊编号、文献类型、子领域及合格的同刊对照数 |
| [controls.csv](controls.csv) | 一篇同刊对照候选 | 每篇撤稿论文按撤稿前引用量由近到远留至多 20 篇，分析取前 5 篇 |
| [topic_controls.csv](topic_controls.csv) | 一篇同主题对照候选 | 字段同上，不限期刊 |
| [control_exclusions.csv](control_exclusions.csv) | 一篇剔除的对照 | 题目复核后剔除，由下一篇递补 |
| [citers.csv](citers.csv) | 一篇论文在撤稿后窗口的施引汇总 | `citers` 为抽取的施引文献数，至多 200。`pubmed` 为带 PubMed 编号的篇数，`tech` 为主领域属计算机、工程、数学或决策科学的篇数，以 `field_known` 为分母 |

接口按年返回的引用数只列非零年份，表中的 0 表示该年没有记录。1,765 篇候选中有 35 篇的总被引多于 2017 至 2026 年合计，最多差 8 次。逐年引用数会随数据库回补而变化，重抓结果可能略有不同。

## 核查日期和撤稿原因

从仓库根目录运行 `python -B -X utf8 propositions/H002-citation-retention/events.py --source data/external/retraction_watch.csv --check`。脚本校验底表 SHA-256、公告类型、唯一 DOI、撤稿年份和全部 1,098 条标记。去掉 `--check` 可重建标记表和报告。使用其他版本的数据须先检查候选池变化。

## 重新抓取

抓取需要联网，并要求本机有撤稿底表。原始回复缓存在不提交的 `data/raw/h002_openalex.json`，中断后重跑会接着做。匿名访问每天约 1,000 次额度，四步合计约用 640 次。设了环境变量 `OPENALEX_API_KEY` 时会自动使用。要取最新数据，先另存旧缓存再删除。

```powershell
python -B -X utf8 propositions/H002-citation-retention/fetch.py cases
python -B -X utf8 propositions/H002-citation-retention/fetch.py controls
python -B -X utf8 propositions/H002-citation-retention/fetch.py topics
python -B -X utf8 propositions/H002-citation-retention/fetch.py citers
```
