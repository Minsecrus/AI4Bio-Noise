# 图 2D 的覆盖条件和样本指数能追到哪一步？

**可以确认 input 的平均覆盖下限为 5。** [Ensinck 的学位论文](https://discovery.ucl.ac.uk/id/eprint/10184466/2/Thesis_ImkeEnsinck_final.pdf#page=80)第 80 页 §2.11 明写 “at least 5 reads per base”，第 9–10 页将第 4 章等与这篇论文相连，第 116 页图 28 对应同组比较。结合[刊本方法](https://elifesciences.org/articles/87860#s4)的 51 格窗口，若逐份判断，门槛就是总和 ≥255。[四项复算](../README.md)没有恰好踩线的组合。对[第五问](../../../../docs/RESEARCH_QUESTIONS.md#第五问)，目前仍缺筛选后逐样本的位置清单。

## 作者报道的算法

Ensinck 等引用的 [Dierks 等，2021，接受稿第 29 页](https://weizmann.elsevierpure.com/ws/portalfiles/portal/111309168/ss_NatureMethods_MultiplexedProfilingFacilitates_2021AM.pdf#page=29)把样本指数定义为预定位置的 IP 覆盖总和除以 input 覆盖总和。这样，单个位点的比值按其 input 覆盖量加权。该定义不按单个文库大小归一化，该文四批酵母扰动还另乘批次系数。同页要求 IP 和 input 分别大于 250 的是另一项位点评分。

因此，两和之比有文献依据。具体实现仍需核对。[Shachar 等，2024](https://doi.org/10.1186/s13059-024-03182-1) 在另一项研究中对已归一化的覆盖量求和再相除。前后两篇都不能证明 Ensinck 等采用了什么归一化、是否跨样本统一过滤，或[四个旧阳性](../../history.md)中哪些实际进入最后的分子、分母。

## 原件复核

| 范围 | 核查结果 |
| --- | --- |
| [2023 年 2 月 10 日预印本](https://www.biorxiv.org/content/10.1101/2023.02.10.528004v1.supplementary-material)、[6 月 2 日修订版](https://www.biorxiv.org/content/10.1101/2023.02.10.528004v2.supplementary-material)和[刊本](https://elifesciences.org/articles/87860#supp6) | 三份补表 6 的 SHA-256 完全相同，均列 1,308 个参考位置。补表 3 的 Strains 表仅首行标题变化，第 2–104 行读取的单元格值一致。FW10388、FW10389 对应记录的分歧在初版已经出现。 |
| [学位论文附表 1，第 191 页](https://discovery.ucl.ac.uk/id/eprint/10184466/2/Thesis_ImkeEnsinck_final.pdf#page=191) | FW10388 两行都写 Npl3，FW10389 两行都写 Pab1，FW10386 两行都写 Slz1。支持[按 GEO 登记配对](../samples/README.md)，仍不能据此裁定实物标签。 |
| [GSE224835](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE224835) 与 [GSE224836](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE224836) | 子系列 76 个样本块与总系列 215 个样本块中的末 76 个一致。两个归档目录列出的 76 条 RDS 文件记录也一致。 |
| [eLife 图 2](https://elifesciences.org/articles/87860#fig2)和 [Crick 存档](https://doi.org/10.25418/crick.23899104) | 刊本 XML 中 17 份图源附件里只有 3 份属图 2，均是补图 1 的印迹或扫描件。Crick 记录仅列刊本 PDF。 |
| [txtools 0.0.7.4](https://github.com/AngelCampos/txtools/tree/29312e3bf1ef9424925c5141134de9e8b6108c81) | 刊本提到这个版本用于将读数分配给基因。检索该版本 19 个 R、Rmd、Markdown 和包说明文件，未命中 Ensinck、sample index 或下列编号。不能据此还原 GEO 提到的内部 R 脚本。 |

[Europe PMC 引用快照](https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=CITES%3A37490041_MED&format=json&pageSize=1000)有 24 条记录，其中 15 条带 PMCID。扣除原文和未取得 XML 的 PMC10474941，[另 13 篇](citing.csv)的 XML 文本中未检出上述两项 GSE、GSE224833、PRJNA932762、PRJNA934509 或图 2D 的四个菌株编号。这一检索不含外部附件，不能排除其他名称下存在分析记录。

## 复核方法

第一条检查[来源清单](sources.csv)和版本指纹。第二条需 PyMuPDF，并按清单核对本地原件，包括[覆盖表来源](../sources.csv)、[菌株表来源](../samples/sources.csv)和 [H024 已存文献](../../../H024-later-evidence/data/sources.csv)。路径相对 `data/raw/tier1_fulltext`。脚本只读原件，不执行外部程序。

~~~powershell
python -B -X utf8 propositions/H026-training-labels/legacy/provenance/check.py --check
python -B -X utf8 propositions/H026-training-labels/legacy/provenance/check.py --check --verify-local
~~~
