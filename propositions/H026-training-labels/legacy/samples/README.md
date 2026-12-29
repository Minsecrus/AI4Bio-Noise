# 图 2D 的 16 份 input 能否找到对应的 IP？

**可以。** [GSE224836](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE224836) 中，与[图 2D](https://elifesciences.org/articles/87860#fig2) 四个菌株编号相符的 32 条记录能配成 [16 对](pairs.csv)。每组都有 Auxin 和 DMSO 两种条件，各两个重复。每对各有一个独立的 input 和 IP 登记号，成品目录中都能找到同名文件。就[第五问](../../../../docs/RESEARCH_QUESTIONS.md#第五问)而言，可以追到样本配对，仍不能由登记号确定每个图点实际用了哪些位置。

## 公开记录的分歧

| 编号 | GEO 标题和基因型 | 图 2D 按列举顺序读 | 图 2 补图 1 按列举顺序读 | [补表 3](https://cdn.elifesciences.org/articles/87860/elife-87860-supp3-v1.xlsx) 的 Strains 表两行 |
| --- | --- | --- | --- | --- |
| FW10388 | Npl3 | Pab1 | Npl3 | B39、B40 均为 Pab1 |
| FW10389 | Pab1 | Npl3 | Pab1 | B41 为 Npl3，B42 为 Pab1 |
| FW10386 | Slz1 | Slz1 | Slz1 | B37、B38 均为 Slz1 |
| FW5737 | untagged | 对照 | 未列 | B43、B44 均未列上述标签 |

两处图注并列列举名称和编号，未逐一注明对应关系。补表 3 的 A 列只在每对首行写编号。按这个格式，FW10389 对应的两行写了不同名称。[学位论文第 191 页](../provenance/README.md)的两行都与 GEO 相符，配对表保留 GEO 的组名。若按图 2D 的编号次序归组，Pab1 与 Npl3 对换，16 对样本及[合计 60/64 次覆盖达标](../README.md)不变。[分别对图](../impact/fits.csv)后，按 GEO 名称分组的八柱平均绝对差在四种复算口径下均较小。公开材料不足以认定实际样本发生调换。

## 复核

从 GEO 的 cell line 筛出四个编号。按同批次标题中除 Input 和 IP 外完全一致的部分配对，再核对基因型和其他样本特征、成品文件名及系列文件目录。条件和重复号取自标题及文件名，32 条记录的 treatment 和 time 字段均为 SPO 和 4h。将 Auxin 对应到图注的 IAA 是根据图示条件作的解释。配对过程不使用图中读数，也无法分辨同组哪一个点属于重复 1。

第一条命令核对配对表与[逐份覆盖表](../coverage.csv)。第二条另核对[原件清单](../sources.csv)中的 SOFT、文件目录、论文 XML，以及[补表 3](sources.csv) 的摘要和内容。原件路径相对 `data/raw/tier1_fulltext`。

~~~powershell
python -B -X utf8 propositions/H026-training-labels/legacy/samples/check.py --check
python -B -X utf8 propositions/H026-training-labels/legacy/samples/check.py --check --verify-local
~~~
