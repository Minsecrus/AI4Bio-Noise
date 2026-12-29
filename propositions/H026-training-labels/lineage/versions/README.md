# 两份旧输出能认出哪一版预测表？

2026 年 12 月 29 日 · [H026 行序核查](../README.md) · [四项计数](counts.csv) · [文件指纹](sources.csv)

**两张名称带 `original` 的表都能对上公开投票分表的命中总数，仍缺原始编号。** 同一账户的 [test_ACC.ipynb](https://raw.githubusercontent.com/chr2117216003/machine_learning/45e16ca9397ee2f44351f89ce9b1b3e42920c602/december_code/test_ACC.ipynb) 与[自动保存副本](https://raw.githubusercontent.com/chr2117216003/machine_learning/45e16ca9397ee2f44351f89ce9b1b3e42920c602/december_code/.ipynb_checkpoints/test_ACC-checkpoint.ipynb) 各有一次输出，列出的输入文件不同。各自先按第一列分组，再以第二列与各 1,307 个正负标签计算合并准确率。原始 JSON 第 14–24 行及第 14–22 行有文件名和数值。按 2,614 行反推，各项只有一个整数命中数能复现输出的 12 位小数。

| 旧输出列出的文件名 | 来自 | 换算命中数 | [公开投票分表](../../ordering/votes.csv)同方法命中数 |
| --- | --- | ---: | ---: |
| PCP_predict_original.csv | 自动保存副本 | 1,806 | 1,806 |
| independent_PCP_predict.csv | 笔记本 | 1,796 | 1,806 |
| GAC_RFH_original.csv | 笔记本 | 1,901 | 1,901 |
| independent_RFHC_GAC_predict.csv | 自动保存副本 | 1,900 | 1,901 |

两条相符的总数来自不同输出，不能证明两个文件一起参与过投票。在同一标签内重排仍能保留这两项总数。四个比率按合并口径均不等于[表 3](../../ordering/reported.csv)相应的 68.89% 或 73.10%。这两个输出没有逐折数值，也无法用文件名中的 `original` 确认原始次序。[52 条差额](../../ordering/README.md)仍取决于前两票是否按候选顺序配对。

## 查到哪些版本

- [机器学习仓库](https://github.com/chr2117216003/machine_learning/tree/c9ef27457479ddf77b73bf5529f851cdd610e4e2)连同 [chr_temp](https://github.com/chr2117216003/machine_learning/tree/a0ee2c4fd762bbe03e6d09467947ede414db46d5) 共 17 次提交。[Bioinfomatics](https://github.com/chr2117216003/Bioinfomatics/tree/57bafc6d71c21c0df710f873e41badc1b1aa5f70) 共 43 次。按 [Git 文件对象去重](history.csv)分别有 566、20 份 CSV。在历史路径中按文件名忽略大小写核对，没找到上述四个名称、三张投票输入名或两个以 `_independent_predict.csv` 结尾的候选输出名。此处只查这两个相关仓库，原实验仓库另见[上级记录](../README.md)。
- GAC_RFH 笔记本的自动保存副本与主文件字节相同，仍是中断的运行。另找回 [2018 年 7 月被删的 PSNP.py](https://github.com/chr2117216003/Bioinfomatics/blob/acef09d5288e52a423cbcb6af853c3c53f89a4d6/Feature_representation/PSNP.py#L219-L220)，其第 102 行按序分折，第 219–220 行写出标签、判别、分数，未写原编号。该程序不能认证早先的 PSNP 分表。
- 两库 [10 个及 6 个公开分叉](snapshots.csv) 的分支和标签仅见一个额外提交，[只修改 README](https://github.com/webbrain-one/Bioinfomatics/commit/851648a9b612f4487a2c7c912f9b9a011c461162)。核查不覆盖未公开或已不可达的历史，也不能排除另有改名的附件。

## 综述表 2 的网址指向哪个工具？

[2021 年 9 月 29 日上线的综述表 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC8517552/#t0010)把 M6Apred-EL、2,614 条、准确率 80.83% 和 `lin-group.cn/server/m6Apred` 列在同一行，引文 53 对应 [Wei 等 2018 年的集成模型](https://doi.org/10.1016/j.omtn.2018.07.004)。这个网址的[2021 年 11 月 29 日](https://web.archive.org/web/20211129111753id_/http://lin-group.cn/server/m6Apred)和[2023 年 6 月 6 日](https://web.archive.org/web/20230606090529id_/http://lin-group.cn/server/m6Apred)两份首页存档字节相同。

沿首页链接另查 **2022 年 1 月 22 日**存档。[引用页](https://web.archive.org/web/20220122135702id_/http://lin-group.cn/server/m6A/Citation.htm)列出 Chen 等的 Scientific Reports 第 5 卷 13859 号论文，对应综述引文 49 的 [2015 年 M6Apred](https://doi.org/10.1038/srep13859)。[数据页](https://web.archive.org/web/20220122153449id_/http://lin-group.cn/server/m6A/data.htm)列出正负各 832 条的基准和正负比 1∶10 的独立测试集，未列三张投票分表或原始行号。这里只核对网页说明，未据此推断附件内容。

**综述中的网址与存档所指的工具不符。** 该入口不能为 H026 补上行号。网页日期均为档案抓取日，首页和子页抓取时间不同。没有核实综述发表当天的网页，也无法由此判断错配何时出现、由谁造成。[固定地址和 SHA-256](mirror.csv)于 2026 年 12 月 29 日核对。

## 核对方法

第一条只读项目内小表。第二条还读取本地 Git 对象、分叉快照、原分表及 [mirror.csv](mirror.csv) 所列综述 XML 和四份网页存档，未运行作者代码或载入模型。

~~~powershell
python -B -X utf8 propositions/H026-training-labels/lineage/versions/verify.py --check
python -B -X utf8 propositions/H026-training-labels/lineage/versions/verify.py --check --verify-local
~~~

本地缓存位于 `data/raw/tier1_fulltext/H026/`。沿用 `neg/` 的两张实验分表。在 `versionscratch/` 下按库名保存两个裸仓库，并向第二个库取回上述分叉提交。脚本按[固定提交](history.csv)遍历所有祖先，对历史路径与文件对象的配对去重后计算摘要。分叉列表来自 GitHub API，`forkrefs.json` 按两个列表的返回顺序保存仓库名到 `git ls-remote --heads --tags` 输出的映射，去除首尾空白后用 Python `json.dumps(..., indent=1)` 写入。动态接口更新后字节可能改变。
