# H013 数据字段

`ladders.csv` 每行是一条阶梯上的一个数。

| 字段 | 含义 |
| --- | --- |
| `ladder_id` | 阶梯编号，如 `protein-1`。同一编号共享任务、数据集和指标 |
| `subfield` | `protein`、`single_cell`、`preclinical` 或 `drug` |
| `task`、`dataset`、`metric` | 任务、数据集、指标 |
| `better`、`perfect` | `higher` 或 `lower`，以及该指标的完美值 |
| `role` | `reported`、`corrected`、`ceiling` 或 `more_data` |
| `condition` | 这个数在什么条件下得到。校正值须写明改了什么 |
| `method` | 模型或实验方法 |
| `value`、`n`、`n_unit` | 数值、分母及其单位 |
| `level` | 与同一阶梯 `corrected` 行的可比等级，`A`、`B` 或 `C` |
| `doi`、`location` | 来源与图表或段落位置 |
| `access` | `local` 为本机原文，`web` 为在线原文，`abstract` 为只读到摘要 |
| `note` | 影响解读的限制 |
