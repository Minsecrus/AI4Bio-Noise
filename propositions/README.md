# 研究命题索引

**先读[研究母题与六个核心问题](../docs/RESEARCH_QUESTIONS.md)**，逐题查看已知结论、证据缺口和下一步工作。项目的 Q1–Q4 沿用原有检索和报告分类，H 编号用于跟踪单项检验。

[一条异常记录的三种去向](SYNTHESIS.md) 是关于异常记录的专题综述。从清洗时失去的观察，到复核后保住的信号，再到需要新数据检验的解释，串联已完成的结果和仍待检验的问题。

| 编号 | 要检验的问题 | 状态 | 当前可读材料 |
| --- | --- | --- | --- |
| [H001](H001-retracted-comparisons/README.md) | 移除撤稿来源后，作者分数相对表内最高对照的高低关系会改变吗？ | 已做首轮复算 | [逐表结果与原文入口](H001-retracted-comparisons/results/report.md) |
| [H002](H002-citation-retention/README.md) | 对齐撤稿年份和论文年龄后，生物医学 AI 论文的引用留存比仍高于肿瘤组吗？ | 31 对中位差 +0.22。剔除同刊 2022 年 6 对后为 +0.14，区间跨零。再匹配两项原因最多 4 对 | [主结果](H002-citation-retention/results/report.md) · [集中撤稿](H002-citation-retention/results/events.md) · [配对顺序](H002-citation-retention/results/matching.md) |
| [H003](H003-evaluation-criteria/README.md) | 固定基准样本后，追加物理有效性要求会改变方法间的相对排序吗？ | 找到一对逆转，未穷举 | [原文定位与比较规则](H003-evaluation-criteria/README.md) |
| [H004](H004-publisher-mix/README.md) | 撤稿原因的学科差异有多依赖出版商构成？ | 已做首轮复算 | [分层数据](H004-publisher-mix/strata.csv) · [计算脚本](H004-publisher-mix/analyze.py) |
| [H005](H005-cleaning-coverage/README.md) | 清洗改善了一致性，还是筛掉了难以测准的对象？ | 总体已核，缺逐对象误差计数 | [公开资料核查与图表](H005-cleaning-coverage/results/audit.md) |
| [H006](H006-background-signal/README.md) | 整体状态预测得准，能否说明模型预测对了变化？ | 待检验 | [同任务基线对照](H006-background-signal/README.md) |
| [H007](H007-evidence-lineage/README.md) | 三篇文章报告同一个 97%，背后有几份独立证据？ | 三处转述指向同一原文，原文分母有冲突 | [引文与原文图表核查](H007-evidence-lineage/README.md) |
| [H008](H008-outcome-visibility/README.md) | 试验主要结果从登记库到论文摘要，在哪一步消失了？ | 6 项窗口完整，2 篇主要论文摘要均有疗效数字。整项成败分组不足 | [逐项追踪](H008-outcome-visibility/results.csv) · [历史版本](H008-outcome-visibility/versions/README.md) |
| [H009](H009-image-denominators/README.md) | 3.8% 和 3.9% 能说明图像重复率多年不变吗？ | 分母已复算，趋势未定 | [原文口径对照](H009-image-denominators/README.md) |
| [H010](H010-rechecking-evidence/README.md) | 回到观测数据重查，能纠正哪些错误，找回哪些信号？ | 已复算两篇，缺纠正与删除的直接比较 | [候选复核、清单交集与外部支持](H010-rechecking-evidence/results/counts.md) |
| [H011](H011-correction-vs-deletion/README.md) | 对可疑记录，纠正比删除多保住了什么？ | 已算两组改标收益下界，组学删除组结果未明 | [三篇研究的分组比较](H011-correction-vs-deletion/results/comparisons.md) |
| [H012](H012-anomaly-followup/README.md) | 哪些异常能在新的观察中留下可信信号？ | 筛查 108 条，跟踪 5 条，另查 4 条实验支持的范围 | [逐项证据](H012-anomaly-followup/results/report.md) · [筛查记录](H012-anomaly-followup/results/screening.md) |
| [H013](H013-layer-separation/README.md) | 评估差、测量限制与剩余难度能否拆开？ | 37 条阶梯中 8 条能算同口径评估差，来自两篇论文。0 条能算遮蔽份额 | [复算表](H013-layer-separation/results/layers.md) · [四图](H013-layer-separation/results/ladders.png) · [源表复核](H013-layer-separation/results/casf.md) |
| [H014](H014-replicate-generalization/README.md) | 训练集见过同一组合，会怎样改变对未见组合的判断？ | 十选八，按 80% 重叠验证调权，未见组合 MSE 在三个面板增加 1.50% 至 2.30%，同组合再测时方向相反 | [找回旧记录](H014-replicate-generalization/results/routing.md) · [调权检验](H014-replicate-generalization/results/weights.md) · [PRISM](H014-replicate-generalization/prism/report.md) · [NCI](H014-replicate-generalization/nci60/report.md) · [GDSC](H014-replicate-generalization/external/report.md) · [非均匀重叠](H014-replicate-generalization/heterogeneity/README.md) |
| [H015](H015-error-structure/README.md) | 同为 10% 的错链率，仅改变哪些记录出错会让模型排名反转吗？ | PRISM 再测时，标识法相对特征法的 MSE 从低 3.43% 变为高 1.13%。同组 MFI 对单板敏感 | [错链曲线](H015-error-structure/results/reversal.png) · [固定总量](H015-error-structure/results/concentration.csv) · [复算与边界](H015-error-structure/data/README.md) |
| [H016](H016-audit-budget/README.md) | 只能复核 1%，查错最多的策略也能挽回最多预测损失吗？ | PRISM 均匀错链时，距离优先平均查出 76.04 条，分歧优先查出 33.58 条，后者挽回的 MSE 为前者的 5.33 倍 | [复核对照](H016-audit-budget/results/audit.png) · [误改代价](H016-audit-budget/results/misrepair.png) · [汇总表](H016-audit-budget/results/summary.csv) |
| [H017](H017-feedback-loop/README.md) | 模型参与十轮复核，库内误差会越来越低，错链却越来越多吗？ | 听从概率 50% 的主情景下，连续八步库内误差下降、错链率上升、留出板旧值重建误差上升。末轮重建略差于冻结组，仍略好于起点 | [逐轮变化](H017-feedback-loop/results/rounds.png) · [听从概率](H017-feedback-loop/results/rates.png) · [对照表](H017-feedback-loop/results/feedback.csv) |
| [H018](H018-monitoring/README.md) | 留多少原始记录，才能及时发现错链增加？ | 十轮主情景中，以 90% 检出和至多 5% 误报为要求，全库留档、高分歧留档和逐轮抽查最低已测预算依次为 5%、1%、0.5% | [累计检出](H018-monitoring/results/timing.png) · [预测警报](H018-monitoring/results/proxy.png) · [预算对照](H018-monitoring/results/budgets.csv) |
| [H019](H019-review-dependence/README.md) | 审核者同样准确、同样常达成一致，多数票能否产生相反后果？ | 可以。同一匿名票簿和个人误放、误拒次数，能对应净减少 3,611 次或净增加 1,455 次错链的两种真值分配 | [错型图](H019-review-dependence/results/overlap.png) · [逐票型反例](H019-review-dependence/results/matched.csv) · [读数回放](H019-review-dependence/results/decisions.png) |
| [H020](H020-link-audit/README.md) | 按票数分层能让修改审核更准吗？ | 主模拟中比例分层让净增估计的均方根误差降低 3.99%，四种方法均正确暂停。临界清单抽查 500 条仍有超过 99% 的概率证据不足 | [审核工具](../link_audit/README.md) · [主对照](H020-link-audit/results/primary.csv) · [预算压力测试](H020-link-audit/boundary.md) |
| [H021](H021-anomaly-evidence/README.md) | 测量异常和旧统计遗漏的模式能支持多大的科学主张？ | 回查五条排除例与历史正反例。第 119 号按公布范围相差至少 32 个百分点，五项具体机制均待独立裁决 | [比较表](H021-anomaly-evidence/results/contrasts.csv) · [来源](H021-anomaly-evidence/data/sources.csv) |
| [H022](H022-error-information/README.md) | 测量错误能否预测真实状态？重复得分能否预测条件差异？ | 已知状态的 97 对中，加入识别信息后由 49 对排对增至 96 对。酵母 61,163 个位置上，沿用组间差在 9 种划分均不及预测零 | [配对图](H022-error-information/results/pairs.png) · [留出对照](H022-error-information/results/repeats.png) · [逐项结果](H022-error-information/results/positions.csv) |
| [H023](H023-known-sites/README.md) | 整体预测很差时，已标记位置中是否仍有可预测的条件差？ | 对齐 369 个位置。相对标记组均差，逐位置旧差在全组多错 18.82%，在高覆盖 158 个位置少错 23.44% | [分组比较](H023-known-sites/results/contrast.png) · [留出结果](H023-known-sites/results/summary.csv) · [分母核查](H023-known-sites/data/README.md) |
| [H024](H024-later-evidence/README.md) | 旧表外的模型分数能预测后来的独立观测吗？ | 206 个候选有 33 个后来同位置入表，加权对照折合 3.11 个。缺逐位置真值和归因于模型的知识修订 | [比较图](H024-later-evidence/results/later.png) · [复算表](H024-later-evidence/results/comparisons.csv) · [证据来源](H024-later-evidence/data/README.md) |
| [H025](H025-old-labels/README.md) | 同样的复查名额，旧表优先对复现已知和寻找遗漏各有什么影响？ | 旧表优先让总命中从 50 增至 79，表外命中从 31 降至 13。另在表外排除复算误报再补齐，命中从 33 降至 16。历史优先权未决 | [名额比较](H025-old-labels/results/budget.png) · [等额替换](H025-old-labels/results/changes.csv) · [历史记录](H025-old-labels/data/README.md) |
| [H026](H026-training-labels/README.md) | 留出时与旧训练标签相冲突的模型判别，后来得到支持了吗？ | 按推定行序，旧负例判阳组入表 12/333，判阴组 0/900。能还原集成分数组合，仍缺样本号 | [144 项回测](H026-training-labels/backtest/README.md) · [十折日志](H026-training-labels/lineage/psnp/README.md) · [均分反推](H026-training-labels/ordering/recovery/README.md) · [投票上限](H026-training-labels/ordering/README.md) · [四项去向](H026-training-labels/legacy/README.md) · [删留对指数的影响](H026-training-labels/legacy/impact/README.md) · [直接复核](H026-training-labels/history.md) |
| [H027](H027-rare-states/README.md) | 单一预测与后来再现的少数状态是否更常冲突？ | 10 对中少数侧分歧 10 对，多数侧 3 对。要求两套历史分类相符后为 5/7 对 2/7。实际工具的误报率未决 | [配对图](H027-rare-states/results/pairs.png) · [条件变化](H027-rare-states/results/sensitivity.csv) · [原件与口径](H027-rare-states/data/README.md) |
| [H028](H028-conditions/README.md) | 增添条件记录和测量摘要，能否辨认同一蛋白的不同状态？ | 31 种蛋白等权，四类概率误差依次为 0.518、0.526、0.458。改变权重可逆转补条件的方向。另核查 Gemini 与 AlphaFold 的四项合作 | [比较图](H028-conditions/results/conditions.png) · [逐条预测](H028-conditions/results/predictions.csv) · [Google 原文与复算](H028-conditions/deepmind.md) |
| [H029](H029-kinome-negatives/README.md) | 能将 AFK 的筛选收益追到具体误标吗？ | 1,689 条的删留明细仍缺。另核 86 条跨家族历史增录，78 条可评分，18 条进前十。三条有直接证据的增录排第 2、36、251 | [档案核查](H029-kinome-negatives/availability.md) · [证据图](H029-kinome-negatives/results/families.png) · [分母和复现](H029-kinome-negatives/data/README.md) |
| [H030](H030-kinome-cases/README.md) | 同位点已有一条命中，会漏掉其他有证据的激酶吗？ | 三例仅一条增录进前十。新旧各一条的 34 个位置中旧酶命中 22 次，增录酶 9 次。按同残基分位重排后为 15 对 5。训练来源仍未核实 | [原图、补表与审稿](H030-kinome-cases/evidence.md) · [比较图](H030-kinome-cases/results/cases.png) · [数据和复现](H030-kinome-cases/data/README.md) |
| [H031](H031-ikk-evidence/README.md) | IKKβ 的 S92 和 T8 都标作直接关系，原始证据相同吗？ | S92 有片段直接支持，另两处检测未给同等支持。读补表可核查细胞来源出入，定位门槛升到 90% 却会漏掉 S92 | [审稿与转引](H031-ikk-evidence/evidence.md) · [比较图](H031-ikk-evidence/results/evidence.png) · [数据和复现](H031-ikk-evidence/data/README.md) |
| [H032](H032-sample-context/README.md) | 样品组成能否区分同一蛋白的不同构象？ | 31 种蛋白平均误差降低 10.66%，逐条对应的优势集中在 CDK2。后公开的 264 条中 85 条可确认后采集 | [比较图](H032-sample-context/results/context.png) · [日期](H032-sample-context/dates/README.md) · [反射](H032-sample-context/btk/README.md) |
| [H033](H033-revision-direction/README.md) | 作者修订是否采用了模型所指的一位错位？ | 四条修订的 78 个 Cα 对齐后均最近于旧版同号位置，未见整段移位，警报真假仍缺独立证据 | [逐段比较](H033-revision-direction/results/comparison.csv) · [训练来源](H033-revision-direction/history/README.md) |
| [H034](H034-independent-review/README.md) | 同一种旧标签中，模型能优先找出另一组专家复核时的分歧吗？ | 527 张探索，另 408 张检验。未标结节或肿块时每人一张，高分组 9/38 对余下 5/117。全片每项查 101 个，结节或肿块、气胸各命中 24、29 项，全反转会新增 77、72 项。另在其中 188 张上查 47 张，异常判断按两人投票期望命中 31 项，模型在同票中排序也命中 31 项 | [资料核对](H034-independent-review/data/README.md) · [方案](H034-independent-review/heldout/protocol.md) · [留出结果](H034-independent-review/heldout/README.md) · [五人比较](H034-independent-review/five/README.md) · [增量图](H034-independent-review/five/five.png) |

## 增加一个命题

先说明这项检验会改变[六问](../docs/RESEARCH_QUESTIONS.md#六问与进度)中哪一问的哪项判断。取得结果时，在对应问题下更新证据与缺口，注明仍有哪些解释无法排除。

1. 复制 [模板](_template/README.md) 到新的 `H编号-short-name/README.md`，取下一个空号。编号一经引用就保留。
2. 先写清楚什么结果会推翻命题。已经看过数据的分析标为探索性，说明哪些判断是看过结果后增加的。
3. 将本命题独有的证据表放进 `data/`，脚本放在该命题目录，生成物放进 `results/`。共用材料直接链接[项目数据](../data/)或[脚本](../scripts/)，不复制整库。
4. 在上表登记。样本不够、结果不支持和无法判断都值得保留。全文只留在本地，提交短摘录、数值、出处及定位。

## 复查已完成的分析

在仓库根目录运行以下命令，从小表离线复算。H032 主比较另需 NumPy。各目录另列原文或原始工作簿核查步骤。[全项目审计](../docs/audit/README.md)另列跨表、版本及引文核查。

```powershell
python -X utf8 propositions/H001-retracted-comparisons/analyze.py --check
python -X utf8 propositions/H002-citation-retention/analyze.py --check
python -X utf8 propositions/H002-citation-retention/events.py --check
python -X utf8 propositions/H002-citation-retention/matching_sensitivity.py --check
python -X utf8 propositions/H004-publisher-mix/analyze.py
python -X utf8 propositions/H005-cleaning-coverage/analyze.py --check
python -X utf8 propositions/H008-outcome-visibility/analyze.py --check
python -X utf8 propositions/H010-rechecking-evidence/analyze.py --check
python -X utf8 propositions/H011-correction-vs-deletion/analyze.py --check
python -X utf8 propositions/H012-anomaly-followup/analyze.py --check
python -X utf8 propositions/H013-layer-separation/merge.py propositions/H013-layer-separation/data/collected --check
python -X utf8 propositions/H013-layer-separation/analyze.py --check
python -X utf8 propositions/H013-layer-separation/verify_casf.py --check
python -X utf8 propositions/H014-replicate-generalization/analyze.py --check
python -X utf8 propositions/H014-replicate-generalization/plate_variation.py --check
python -X utf8 propositions/H014-replicate-generalization/external/analyze.py --check
python -X utf8 propositions/H014-replicate-generalization/selection.py --check
python -X utf8 propositions/H014-replicate-generalization/ranking.py --check
python -X utf8 propositions/H014-replicate-generalization/heterogeneity/analyze.py --check
python -X utf8 propositions/H014-replicate-generalization/nci60/analyze.py --check
python -X utf8 propositions/H014-replicate-generalization/nci60/partitions.py --check
python -X utf8 propositions/H014-replicate-generalization/prism/analyze.py --check
python -X utf8 propositions/H014-replicate-generalization/weights.py --check
python -X utf8 propositions/H014-replicate-generalization/routing.py --check
python -X utf8 propositions/H014-replicate-generalization/nci60/weight_partitions.py --check
python -X utf8 propositions/H015-error-structure/analyze.py --check
python -X utf8 propositions/H016-audit-budget/analyze.py --check
python -X utf8 propositions/H017-feedback-loop/analyze.py --check
python -X utf8 propositions/H018-monitoring/analyze.py --check
python -X utf8 propositions/H019-review-dependence/analyze.py --check
python -X utf8 propositions/H020-link-audit/analyze.py --check
python -X utf8 propositions/H020-link-audit/boundary.py --check
python -X utf8 propositions/H021-anomaly-evidence/analyze.py --check
python -X utf8 propositions/H022-error-information/analyze.py --check
python -X utf8 propositions/H023-known-sites/analyze.py --check
python -X utf8 propositions/H024-later-evidence/analyze.py --check
python -X utf8 propositions/H025-old-labels/analyze.py --check
python -X utf8 propositions/H026-training-labels/analyze.py --check
python -X utf8 propositions/H026-training-labels/ordering/analyze.py --check
python -X utf8 propositions/H026-training-labels/ordering/recovery/analyze.py --check
python -X utf8 propositions/H026-training-labels/ordering/rounding/analyze.py --check
python -X utf8 propositions/H026-training-labels/ordering/blocks/analyze.py --check
python -X utf8 propositions/H026-training-labels/lineage/psnp/analyze.py --check
python -X utf8 propositions/H026-training-labels/lineage/versions/verify.py --check
python -X utf8 propositions/H026-training-labels/legacy/check.py --check
python -X utf8 propositions/H026-training-labels/legacy/samples/check.py --check
python -X utf8 propositions/H026-training-labels/legacy/figure/check.py --check
python -X utf8 propositions/H026-training-labels/legacy/provenance/check.py --check
python -X utf8 propositions/H026-training-labels/legacy/impact/analyze.py --check
python -X utf8 propositions/H026-training-labels/backtest/inputs/check.py --check
python -X utf8 propositions/H026-training-labels/backtest/dates/check.py --check
python -X utf8 propositions/H026-training-labels/backtest/analyze.py --check
python -X utf8 propositions/H026-training-labels/backtest/swaps.py --check
python -X utf8 propositions/H026-training-labels/backtest/limits/analyze.py --check
python -X utf8 propositions/H027-rare-states/analyze.py --check
python -X utf8 propositions/H028-conditions/analyze.py --check
python -X utf8 propositions/H029-kinome-negatives/analyze.py --check
python -X utf8 propositions/H030-kinome-cases/analyze.py --check
python -X utf8 propositions/H031-ikk-evidence/analyze.py --check
python -X utf8 propositions/H032-sample-context/analyze.py --check
python -X utf8 propositions/H032-sample-context/dates/audit.py --check
python -X utf8 propositions/H033-revision-direction/analyze.py --check
python -X utf8 propositions/H034-independent-review/analyze.py --check
python -X utf8 propositions/H034-independent-review/heldout/analyze.py --check
python -X utf8 propositions/H034-independent-review/five/analyze.py --check
python -X utf8 link_audit/examples/second_reader/verify.py --check
```
