# H005 数据出处与字段

核查日期为 2026 年 12 月 26 日。全文与作者笔记本仅留在本机的 `data/raw/tier1_fulltext/H005/`。审计脚本离线读取结构化摘录，传入 `--source` 时解析指定文件中的指标定义、保存的文本输出及两个目录的计数字段。未执行作者代码。同一研究的不同来源不能当成多次独立验证。

| 文件 | 来源及位置 | 说明 |
| --- | --- | --- |
| [published.csv](published.csv) | [Landrum & Riniker 2024](https://doi.org/10.1021/acs.jcim.4c00049)，第 1564–1565 页表 1、表 2 | 逐行对照期刊页面图像，录入计数、R²、τ、MAE、两个超阈值比例和三个 MCC。默认与扩展范围分开。 |
| [supplement.csv](supplement.csv) | [ACS 补充资料](https://doi.org/10.1021/acs.jcim.4c00049.s001)，第 S1 页表 S1 | 按表内原顺序，八行分别对应保存输出的单元 55–62。 |
| [saved.csv](saved.csv) | [作者笔记本的固定版本](https://github.com/rinikerlab/overlapping_assays/blob/ad82d12bdc5a10b20e5a294c6be4478221339ac7/ChEMBL32_OverlappingIC50s-paper.ipynb) | 单元序号为文件中 cells 数组下标，从 0 起，包含 Markdown 单元。执行计数在文件中重复，不作为标识。 |
| [counts.csv](counts.csv) | 同一笔记本各单元的分类汇总 | 依次记录 2×2 矩阵的左上、右上、左下、右下，三种阈值共 30 张。 |
| [catalog.csv](catalog.csv) | [IC₅₀ 目录](https://github.com/rinikerlab/overlapping_assays/blob/ad82d12bdc5a10b20e5a294c6be4478221339ac7/datasets/IC50_datasets.yaml) 与 [Kᵢ 目录](https://github.com/rinikerlab/overlapping_assays/blob/ad82d12bdc5a10b20e5a294c6be4478221339ac7/datasets/Ki_datasets.yaml) | 按同一对象拥有的目录条目数、其中达 500 点的条目数分组，末列为满足该组合的对象数。未读取逐条测量值。 |

作者笔记本单元 4 的 `show_comparison_paper` 用 `median_absolute_error` 计算 MAE，本文据此将 `mae` 解释为绝对误差中位数。两个比例分别按绝对差值严格大于 0.3、1.0 的点数除以总点数，显示到小数点后两位。单元 4 的定义和十处调用均按文本核对，无法由此断定历史执行顺序。

结果表中 min、max、pruned 分别指论文的宽松、严格、严格并追加排除。点数和实验对数的百分比均以相同读数和范围内的 min 作分母。delta 列为相对 min 的差值，pp 表示百分点。对象数、实验对数和点数不可互换。

[舍入界限表](../results/rounding_bounds.csv)仅列默认 IC₅₀。loose、strict 的 min 与 max 列是能显示成原比例的最小与最大整数分子。drop 采用宽松减严格，与 coverage.csv 的 delta 符号相反。fraction 列以分数保留精确界限，pp 列以百分点显示。上下限仅描述舍入引起的不确定性。

## 文件指纹

- [原文公开 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC10934815.1/PMC10934815.1.pdf) 在本地记为 `pmc.pdf`，SHA-256 为 `65067d04c4332891e8dd21abafa5d03c8bb9a75347f795b640b4252f11aeaf4a`。
- [补充资料 PDF](https://ndownloader.figshare.com/files/44666902) 在本地记为 `si.pdf`，SHA-256 为 `906140c64a77d337f27af1d1e9e41076a2852b97bc9180ad5f29707b703d1a0c`。
- 作者仓库固定到提交 `ad82d12bdc5a10b20e5a294c6be4478221339ac7`。三个原始文件的 SHA-256 见[脚本 HASHES](../analyze.py)。按原文件字节验证，若本地 Git 自动转换换行符，请使用原始下载文件。
- 本轮 PDF 对照由 AI 阅读页面完成。复核命令能验证已摘录的数值及笔记本输出，不能替代人工读表。
