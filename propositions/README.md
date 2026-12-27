# 研究命题索引

这里按一个可以被数据推翻的问题组织材料。每个目录从 `README.md` 开始，列出研究对象、判断标准、证据和当前结论。全项目的 Q1–Q4 仍用于组织报告，H 编号用于跟踪独立检验。

**建议先读 [一条异常记录的三种去向](SYNTHESIS.md)**。从清洗时失去的观察，到复核后保住的信号，再到需要新数据检验的解释，串联已完成的结果和仍待检验的问题。

| 编号 | 要检验的问题 | 状态 | 当前可读材料 |
| --- | --- | --- | --- |
| [H001](H001-retracted-comparisons/README.md) | 移除撤稿来源后，作者分数相对表内最高对照的高低关系会改变吗？ | 已做首轮复算 | [逐表结果与原文入口](H001-retracted-comparisons/results/report.md) |
| [H002](H002-citation-retention/README.md) | 对齐撤稿年份和论文年龄后，生物医学 AI 论文的引用留存比仍高于肿瘤组吗？ | 已配对 31 对，差距仍在但集中于一本期刊，归因未定 | [结果与解释](H002-citation-retention/README.md) · [全部数值](H002-citation-retention/results/report.md) |
| [H003](H003-evaluation-criteria/README.md) | 固定基准样本后，追加物理有效性要求会改变方法间的相对排序吗？ | 找到一对逆转，未穷举 | [原文定位与比较规则](H003-evaluation-criteria/README.md) |
| [H004](H004-publisher-mix/README.md) | 撤稿原因的学科差异有多依赖出版商构成？ | 已做首轮复算 | [分层数据](H004-publisher-mix/strata.csv) · [计算脚本](H004-publisher-mix/analyze.py) |
| [H005](H005-cleaning-coverage/README.md) | 清洗改善了一致性，还是筛掉了难以测准的对象？ | 总体已核，缺逐对象误差计数 | [公开资料核查与图表](H005-cleaning-coverage/results/audit.md) |
| [H006](H006-background-signal/README.md) | 整体状态预测得准，能否说明模型预测对了变化？ | 待检验 | [同任务基线对照](H006-background-signal/README.md) |
| [H007](H007-evidence-lineage/README.md) | 三篇文章报告同一个 97%，背后有几份独立证据？ | 三处转述指向同一原文，原文分母有冲突 | [引文与原文图表核查](H007-evidence-lineage/README.md) |
| [H008](H008-outcome-visibility/README.md) | 试验主要结果从登记库到论文摘要，在哪一步消失了？ | 待补登记资料 | [逐项追踪方案](H008-outcome-visibility/README.md) |
| [H009](H009-image-denominators/README.md) | 3.8% 和 3.9% 能说明图像重复率多年不变吗？ | 分母已复算，趋势未定 | [原文口径对照](H009-image-denominators/README.md) |
| [H010](H010-rechecking-evidence/README.md) | 回到观测数据重查，能纠正哪些错误，找回哪些信号？ | 已复算两篇，缺纠正与删除的直接比较 | [候选复核、清单交集与外部支持](H010-rechecking-evidence/results/counts.md) |
| [H011](H011-correction-vs-deletion/README.md) | 对可疑记录，纠正比删除多保住了什么？ | 已算两组改标收益下界，组学删除组结果未明 | [三篇研究的分组比较](H011-correction-vs-deletion/results/comparisons.md) |
| [H012](H012-anomaly-followup/README.md) | 哪些异常能在新的观察中留下可信信号？ | 筛查 108 条，跟踪 5 条，另查 4 条实验支持的范围 | [逐项证据](H012-anomaly-followup/results/report.md) · [筛查记录](H012-anomaly-followup/results/screening.md) |
| [H013](H013-layer-separation/README.md) | 报告值、去水分值、测量上限、增数据效应——四层拆开后，人为水分和自然复杂度各占多少？ | 四子领域 37 阶梯已拆层；结构预测可能接近上限（B 级），单细胞指标饱和，对接水分存在但无法定量遮蔽份额，亲和力/药物响应差距未分 | [拆层表](H013-layer-separation/results/layers.md) · [四面板图](H013-layer-separation/results/ladders.png) · [正文](H013-layer-separation/README.md) |

## 增加一个命题

1. 复制 [模板](_template/README.md) 到新的 `H编号-short-name/README.md`，取下一个空号。编号一经引用就保留。
2. 先写清楚什么结果会推翻命题。已经看过数据的分析标为探索性，说明哪些判断是看过结果后增加的。
3. 将本命题独有的证据表放进 `data/`，脚本放在该命题目录，生成物放进 `results/`。共用材料直接链接[项目数据](../data/)或[脚本](../scripts/)，不复制整库。
4. 在上表登记。样本不够、结果不支持和无法判断都值得保留。全文只留在本地，提交短摘录、数值、出处及定位。

## 复查已完成的分析

在仓库根目录运行以下命令。八项分析均使用 Python 标准库，可以离线复算。[全项目审计](../docs/audit/README.md)另列跨表、版本及引文核查。

```powershell
python -X utf8 propositions/H001-retracted-comparisons/analyze.py --check
python -X utf8 propositions/H002-citation-retention/analyze.py --check
python -X utf8 propositions/H004-publisher-mix/analyze.py
python -X utf8 propositions/H005-cleaning-coverage/analyze.py --check
python -X utf8 propositions/H010-rechecking-evidence/analyze.py --check
python -X utf8 propositions/H011-correction-vs-deletion/analyze.py --check
python -X utf8 propositions/H012-anomaly-followup/analyze.py --check
python -X utf8 propositions/H013-layer-separation/analyze.py --check
```
