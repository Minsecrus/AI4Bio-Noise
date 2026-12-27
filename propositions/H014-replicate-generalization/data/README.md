# H014 主面板数据与追溯

来源为 Wang 等（2020），[A statistical framework for assessing pharmacological responses and biomarkers using uncertainty estimates](https://doi.org/10.7554/eLife.60352)，eLife 9:e60352。[期刊附件 3](https://cdn.elifesciences.org/articles/60352/elife-60352-supp3-v3.xlsx)与 [PMC 开放归档](https://pmc-oa-opendata.s3.amazonaws.com/PMC7746236.1/elife-60352-supp3.xlsx)在本次核对时字节一致。原文按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 发布。本目录保留本项目重新汇总的板级数据，未复制原始工作簿。

- 原件的 SHA-256 为 `1a796da5a6e8a46d49cc40e49251a7b0488af30f0c21f1d8701714ec8b1a9bd3`。本机复用 `data/raw/tier1_fulltext/H013/elife-60352-supp3.xlsx`，路径按最初搜集时的命题保留。
- 工作表 `GP_Supplementary_Table_S3` 的 `A2:Q58654` 含表头和 58,652 行位置记录。以 A 列板号与 L 列位置检查是否重复。86 块板分别对应 86 个扫描号。每板保留 M 列标为 NC-1 的 126 个对照和 26 个药物各 7 个信号，其他标记不计。
- 按 B 列 Date_Created 分三个名义批次。第二批的 B、D 列为 Excel 序列值 42554.958333333336、42677.958333333336，直接相减相隔 123 天，可能涉及月日解析。只使用三组不同标记，未修订时间，也不使用先后次序或间隔。独立核对按 D 列 Date_Scanned 分组，得到相同记录。
- 论文 Methods 的 Drug screening 小节说明每次三块技术重复板。现有附件中 30 个批次与细胞系组合有 26 个齐三板、4 个只有两板。完整保留所见的 86 块板，不补值。三个批次内每个药物与细胞系组合累计有 8 或 9 块板。

## 派生文件

| 表 | 一行代表什么 | 关键列 |
| --- | --- | --- |
| [plates.csv](plates.csv) | 一块板中的一种药物，共 2,236 行 | `batch` 为名义批次，`plate`、`cell`、`drug` 来自 A、E、N 列。其余五列为对照数、对照和、中位数、七信号和、中位数，原始强度来自 Q 列 |
| [queries.csv](../results/queries.csv) | 一种模型、标签预算、训练批、细胞系与目标药物，共 4,680 行 | `heldout_mse`、`exposed_mse`、`mixed_mse` 分别为严格留出、强制重叠、允许重叠的平均平方误差。`spread` 为两测试读数之差的平方除以 4 |
| [sensitivity.csv](../results/sensitivity.csv) | 一次删组、指定训练批或变换汇总的复算 | 记录 8 标签重叠偏差、严格留出时增至 8 标签的收益、1NN 与 3NN 交点和三项模型差。若无唯一交点则留空 |

对照列在同一块板的 26 行重复，不可把它们当成独立对照。主信号为 `(signal_sum/7)/(reference_sum/n_reference)`。先逐板求商，再在相同批次、细胞系和药物内等权平均。共 780 个批均值。计算步骤和分母见[协议](../protocol.md)。

## 如何核对

从仓库根目录运行。已有原件时可去掉下载选项。第一条核查哈希、表头、记录数、主键、板内条目、对照数和汇总表。第二条独立使用另一列分批，用有理数还原板信号，再直接穷举 210 或 45 种训练集合，逐一核对误差表和异批对照。

```powershell
python -B -X utf8 propositions/H014-replicate-generalization/extract.py --download --check
python -B -X utf8 propositions/H014-replicate-generalization/verify_independent.py
```

[GDSC 的外部来源、对象排除、编号和选样](../external/README.md)另列。两个数据集使用不同终点，误差的绝对数值不能合并。
