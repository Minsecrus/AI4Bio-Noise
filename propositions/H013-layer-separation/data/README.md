# H013 数据字段

[ladders.csv](ladders.csv) 每行是一条阶梯上的一个数。[collected](collected/) 保留四个领域最初的取数与 AI 核查表，其中有已纠正的数字和结论。引用时使用 [merge.py](../merge.py) 逐项修订后的合并表。脚本检查每个修订键只命中一行，未改写原始表。

| 字段 | 含义 |
| --- | --- |
| `ladder_id` | 阶梯编号，如 `protein-1`。同一编号共享任务、数据集和指标 |
| `subfield` | `protein`、`single_cell`、`preclinical` 或 `drug` |
| `task`、`dataset`、`metric` | 任务、数据集、指标 |
| `better`、`perfect` | `higher` 或 `lower`，以及该指标的完美值 |
| `role` | `reported` 为原评估，`corrected` 为改变条件后的评估，`ceiling` 为候选重复参照，`more_data` 为增加数据的记录，`reference` 单列推导值、模拟、功效期望或不同量纲的参照 |
| `condition` | 这个数在什么条件下得到。校正值须写明改了什么 |
| `method` | 模型或实验方法 |
| `value`、`n`、`n_unit` | 数值、分母及其单位 |
| `level` | 可比等级 `A`、`B` 或 `C`，定义见[协议](../protocol.md)。没有配对行的等级不能单独作为可比证据 |
| `doi`、`location` | 来源与图表或段落位置 |
| `access` | `local` 为本机原文，`web` 为在线原文，`abstract` 为只读到摘要 |
| `note` | 影响解读的限制 |

`ceiling` 沿用首轮列值，不能从这个名称推出测量上限。缺失分母保留空白。不同阶梯可能复用同一论文或同一组数值。改变评估条件时也可能改变指标，须结合等级与备注解读。

[casf_runs.csv](casf_runs.csv) 是复核时另外提取的 65 条源表汇总，记录了图表、测试集、方法、划分、配置和每次得分。见[逐工作簿定位](../source_review.md)。该表用于复算和敏感性分析，未向首轮 37 条阶梯添加新分母。
