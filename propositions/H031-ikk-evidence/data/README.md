# H031　原件、口径与复查

[结论与图](../README.md) · [证据阅读记录](../evidence.md) · [分析约定及追加项](../protocol.md) · [来源清单](sources.csv)

## 文件分工

2026-12-28 记录本地快照，2026-12-29 完成全项目核查。每份原件在 [sources.csv](sources.csv) 有相对路径、实际保存字节数、SHA-256 和取得地址。沿用 H029、H030 已取得的文件。归档原件位于项目根目录下被忽略的 `data/raw/tier1_fulltext/`。动态网页、接口、蛋白组和 latest 档案会变化，重新下载要核对散列。当前校验针对缓存版本，不保证后来能从同一地址取得相同字节。

| 文件 | 来自哪里、如何使用 |
| --- | --- |
| [figure4.csv](figure4.csv)、[figure8.csv](figure8.csv) | 人工按 Iguchi 等论文 PDF 第 7、11 页核图。图 4D 位置、整数和百分比与补表对读，表中 row 为工作簿实际行号。图 8 的 146 个运动神经元与 55 个少突胶质细胞、五位患者见图注，程序对原文另作核对 |
| [interpretations.csv](interpretations.csv)、[review.csv](review.csv) | 人工按审稿页、终稿面板作判读。review_assay 区分作者直接报告、类似未检出、未见该位点结果和有支持。0 仅指该图未展示或该段未列候选 |
| [detail.csv](detail.csv)、[workbook.csv](workbook.csv) | 从 Data S1 提取 Q13148 全部 97 个明细行、文件属性及第 3 行蛋白汇总。不导出肽段字符串。蛋白汇总行中的两组肽段数 49、50 及谱图匹配数 4,098、4,568 是作者汇总，不能以行数、谱图数作为独立生物重复数 |
| [signor.csv](signor.csv)、[archives.csv](archives.csv) | SIGNOR 下载与两种网页对应编号，引用句去首尾空白后取 SHA-256。OmniPath 按人、异构体 1、磷酸化、Q13148 及准确位置查七个快照，any_enzymes 保留全部同位置记录，ikbkb 表示有无 O14920 条目 |
| [models.csv](models.csv) | AFK 按底物和一基位置定位，要求序列校验值相同，名次按大于等于目标值的个数计。无行则分数和名次留空。PhosLLPS 表 S6 按完整 49 行核坐标后只保留四个相关位置，prob 按原预测类别照录 |
| [searches.csv](searches.csv)、[citations.csv](citations.csv)、[coding.csv](coding.csv) | 检索式与返回编号，施引 XML 的参考文献 id、正文段落及人工分类。paragraph_1based 按 XML body 下所有 p 元素的文档顺序从 1 起，含图注和嵌套段落。study 为用于合并预印本的期刊 DOI，不能据此认定团队独立 |
| [background_flow.csv](background_flow.csv)、[background.csv](background.csv) | 人鼠背景核对的输入流程、行号、对应人参考编号、长度、两列各自最高分和同一行两列较小值的最大值。只存阈值检查所需的派生量。未做近似匹配的行留空 |

## 位置与筛选

工作簿第 2 行固定条件，D 为 WT，E 为 SA。第 4 行给出字段名，F 为修饰标注，G 为定位输出。按 C 列筛出 Q13148，并验证每条肽段在 [UniProt Q13148](https://rest.uniprot.org/uniprotkb/Q13148.json) 参考序列上有唯一位置。局部坐标与参考坐标均从 1 开始。多处磷酸化按原行保留，不把一行拆成多份独立证据。定位列只给一套数值，未将其归给某一列的某张谱图。Excel 分组隐藏状态仅是显示属性。

[25 行结果](../results/phospho.csv)的 assigned_min 取 F 标注集合中 G 值的最小值。若一行有 k 处修饰，kth_highest 取该行全部 G 值中的第 k 高值，作为另一种筛选口径。无数值的 8 行保留原提示。只有在要求定位阈值时才排除它们。定位边界并列不作任意打破。两列鉴定分缺一列的行仍保留，空白和数值 0 有区别。

[结果表](../results/summary.csv)区分明细行、不同位置、检索条目和发表链。图 4D 的[对照表](../results/figure4.csv)、[阈值窗口](../results/cutoffs.csv)、[排名](../results/rankings.csv)、[两列对照](../results/paired.csv)按同一个明细分母计算。窗口计算先找入选行在两轴的最小值，再找另一轴仍合格的未入选行的最大值，最后逐行排除中间另有不可分的点。区间左开右闭。程序没有将任何筛选解释为作者实际使用的显著性标准。

## 背景核对

[HEK293T 记录](https://www.cellosaurus.org/CVCL_0063)与 [Neuro-2a 记录](https://www.cellosaurus.org/CVCL_0470)按 Cellosaurus 的 OX 字段核对。论文第 17 页指明原研究检索 2020 年 3 月人库。本次独立参照是 UniProt 返回头所列 2026_04 版本，[人 UP000005640](https://www.uniprot.org/proteomes/UP000005640) 和 [鼠 UP000000589](https://www.uniprot.org/proteomes/UP000000589) 分别返回 286,017 和 237,380 条 FASTA 记录，含可得异构体和未审校条目。每条记录的物种编号均再核一次。记录数不等于基因数。

1. [背景脚本](../background.py)扫描完整工作表的 50,256 个肽段明细。依次排除 2,999 个多编号组明细、205 个目标蛋白明细、423 个名称含 keratin 或基因名以 KRT 开头的明细及 3,380 个长度不足 9 的明细。按原表检索结果归组，未重搜原始谱图。
2. I 与 L 合并后，38,611 种不同序列。在过滤后的单编号记录间再排除跨编号歧义。保留任一列最高分达到 30 的 12,897 种。其中 12,841 种能在当前人参考的对应编号中完整复现。其余 56 种不纳入，未尝试把旧编号强行另配。主比较要求至少一条原行两列都达到阈值，不用两条各有一列高分的行拼合。
3. 对入选项检索鼠参考的全部等长连续窗口。精确对比仍合并 I/L。长度至少 14 且双列均 ≥ 50 的敏感性对照，额外容许一处替换。两段不重叠的七位前缀中至少一段必然保持相同，按这两段定位后逐窗校验。这里不容许插入或缺失。没有用近似对比去改原始蛋白鉴定。
4. [11 种口径](../results/background.csv)中 no_mouse 表示满足人参考条件、又未在所用鼠参考中匹配。no_mouse_accessions 和 at_least_two 分别数这类肽段覆盖的不同人蛋白编号和至少有两条的编号。同一蛋白内记录可能重叠，不能作为彼此独立的物种判定票。主结论只涉及人源背景相容性。检索库选择、参考版本、污染和混合来源使反向推断细胞株仍不可靠。

## 复查

在仓库根目录运行。第一条命令只需 Python 标准库和仓库里的 CSV。测试包含印刷 0 与空白、坐标、选择窗口、施引合并、物种匹配和同边际反例。

```powershell
python -B -X utf8 propositions/H031-ikk-evidence/analyze.py --check
python -B -X utf8 -m unittest discover -s tests -p test_ikk_evidence.py
```

本地另有原件时，前两条核对 59 份文件、抽取表与背景匹配，依赖 PyMuPDF 及 H030 的工作簿读取函数。分析命令去掉 `--check` 会重新生成 11 个结果表。制图使用 Pillow，默认字体为微软雅黑，其他平台可指定环境变量 H031_FONT 与 H031_BOLD。

```powershell
python -B -X utf8 propositions/H031-ikk-evidence/extract.py --check
python -B -X utf8 propositions/H031-ikk-evidence/background.py --check
python -B -X utf8 propositions/H031-ikk-evidence/figure.py
```

程序核对原件摘要、锚点、坐标与数值。图中未检出等判断仍来自原作者的文字和人工读图。图 8 的[条件界限](../results/tissue.csv)与[假设分配](../results/constructions.csv)分表保存。未改变正式文献池、人工核验状态、H029 的样本定义或 H030 的三例分级。
