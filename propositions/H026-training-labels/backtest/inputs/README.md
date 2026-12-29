# 哪些回测输入在当时已经公开？

[回测结果](../README.md) · [结局时间线](../dates/README.md) · [回测方案](../protocol.md) · [历史名单与复核](../../history.md) · [补充原件清单](sources.csv) · [核查脚本](check.py)

**截至 2022 年 8 月 12 日，已有可核对的独立存档覆盖 PSNP 单项得分、基准清单和匹配所用的两份参考文件。** 16 对样本在 GEO 的公开日期为 2023 年 6 月 15 日。因此，对[第三问](../../../../docs/RESEARCH_QUESTIONS.md#第三问)和[第四问](../../../../docs/RESEARCH_QUESTIONS.md#第四问)，应分别判断旧距离 D、模型分数 P 与样本观测 O 的时间先后。这里核查的是输入。结局有无更早披露须另查预印本和补表，单看刊本年份无法判断。把距离和观测转成排序、等权合并及设定复核名额，都是本次事后复算的选择。

## 旧距离和排除依据

| 记录 | 公开证据及其用途 |
| --- | --- |
| 2013 年 11 月 21 日、22 日 | [Schwartz 等](https://doi.org/10.1016/j.cell.2013.10.047)在线，次日 [GSE51583](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE51583) 公开。D 取原补表 S1 的 F 列记录值。1,308 项中有一项与重算位移不同，沿用当年记录。 |
| 2015 年 9 月 30 日 | [配套数据论文](https://doi.org/10.1016/j.dib.2015.09.008)在线。历史基准和后来模型使用的文件之间如何核对，见[基准核查](../../data/README.md)。 |
| 2019 年 6 月 27 日 | [Garcia-Campos 等](https://doi.org/10.1016/j.cell.2019.06.013)的[存档稿](../../../H025-old-labels/data/sources.csv)第 19 页记载发表日，第 27 页给出 41 nt 界线，第 31 页图 S3D 标明四个直接复核项。按旧表距离大于 41 取 148 项，再按身份排除这四项，余 144 项。四项的阴性判断来自正文与原图，S4 的 AB 列空白保留为缺值。 |

## 两条独立存档记录

- **模型分数 P。** [M6APred-EL 论文](https://doi.org/10.1016/j.omtn.2018.07.004)于 2018 年 7 月 9 日在线，所引工具页面不能单独证明当时已发布逐行分数。Software Heritage [2021 年 9 月 10 日的首次访问](https://archive.softwareheritage.org/api/1/origin/https://github.com/chr2117216003/M6APred-EL/visit/1/)保存了[快照](https://archive.softwareheritage.org/api/1/snapshot/9502efd1485456773ccfeeccfe7232caac043a28/)，默认分支指向 2018 年 3 月 23 日提交 `e28ab43`。[实验目录](https://archive.softwareheritage.org/api/1/directory/d46fc68377950f9850962e30e0bc72892bfde6c8/)内的 `PSNP.csv`、`PSNP.ipynb` 和 `m6a_data.txt` 均与现用文件的 SHA-256 和字节数相符。2017 年 11 月 28 日的提交中已有相同字节的分数表。提交日期不足以认定首次公开日。存档也无法补足分数行的原始编号或训练日志，逐行关联仍依赖[推定顺序](../../data/README.md#为什么只用一张单项表作主比较)。
- **匹配所用参考。** [H023](../../../H023-known-sites/data/sources.csv) 和 [H024](../../../H024-later-evidence/data/sources.csv) 清单中的 EpiNano 链接指向 2026 年 3 月 2 日提交 `2ca4b05`。Software Heritage [2022 年 8 月 12 日的第 11 次访问](https://archive.softwareheritage.org/api/1/origin/https://github.com/novoalab/EpiNano/visit/11/)保存了[快照](https://archive.softwareheritage.org/api/1/snapshot/bdf8f1c7d4cd21464714c9d66f625a43cc87aebe/)，默认分支指向 `b0bd00d`。[参考目录](https://archive.softwareheritage.org/api/1/directory/5797f3e1a3efcbba203a63cfb04ea6c5a6357628/)记录的 `known.modifications.txt` 与 `Yeast_sk1.fa` 的 SHA-256 和字节数逐件与本地原件相符。匹配依据至少在该存档日已存在，不能据此推断作者当年采用了同一匹配步骤。

## 样本观测 O

[GSE224835](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE224835) 和上级系列 [GSE224836](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE224836) 都于 2023 年 2 月 8 日提交，6 月 15 日公开，系列记录最后更新于 10 月 9 日。[图 2D 对应的 32 条样本记录](../../legacy/samples/pairs.csv)的公开和最后更新日期均为 6 月 15 日。子系列 76 条中，标题带 `600_AMlib6` 的有 48 条，本次的 32 条全在其中。余下 28 条带 `515_AMlib3`。这 32 份成品表的目录时间为 2 月 7 日，归档包时间为 6 月 16 日。文件时间不能替代样本公开日，也不能证明下载时看到的每个字节当时都相同。

[Ensinck 等刊本](https://elifesciences.org/articles/87860#fig2)于 2023 年 7 月 25 日在线。仅凭图 2D 的四个编号和 GEO 即可[配成 16 对](../../legacy/samples/README.md)。Npl3 与 Pab1 对应顺序的分歧不影响合并后的样本范围。[刊本方法](https://elifesciences.org/articles/87860#s4)给出 51 格窗口和平均覆盖 5。本次逐份取总和 ≥255，门槛等号及逐份应用属于事后复算口径。

[UCL 学位论文页面](https://discovery.ucl.ac.uk/id/eprint/10184466/)的 `eprints.date` 为 2023 年 12 月 28 日，`eprints.datestamp` 为 2024 年 1 月 12 日 09:14:43。现有记录无法确认全文在 2023 年底前已经公开。[论文对覆盖下限和样本名称的说明](../../legacy/provenance/README.md)仅作事后旁证。

## 复核

第一条命令核对 27 项来源的摘要字段、两版分数表摘要和 32 个样本编号的数量。第二条需要本地原件和 PyMuPDF，另逐件核对摘要，沿两次访问记录、快照、默认分支提交、根目录、子目录核对五份文件的摘要与长度，并检查文献和 GEO 日期。脚本只读，不执行存档中的程序。原件路径相对 `data/raw/tier1_fulltext`，本目录只增加[来源元数据清单](sources.csv)、说明及核查脚本。

~~~powershell
python -B -X utf8 propositions/H026-training-labels/backtest/inputs/check.py --check
python -B -X utf8 propositions/H026-training-labels/backtest/inputs/check.py --check --verify-local
~~~
