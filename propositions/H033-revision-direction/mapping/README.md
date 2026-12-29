# H033 · 模型到底点名了哪一段？

2026 年 12 月 29 日 · [修订比较](../README.md) · [编号对照表](mapping.csv) · [原件核查](check.py)

**四条作者修订的核心区间没有编号冲突。** 对照 6GZ3 存在一位差异，但两种读法都在图 9b 标出的区间内。位移方向还有单独的歧义，比较时应同时保留原位和两个相邻方向。

## 原文与档案各自使用的编号

[Sánchez Rodríguez 等，2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11533997/) 第 2.1 节说明先按 PDB 参考序列比对再重编号，图 9 附近说明链名沿用作者链名。链名和残基号要分别检查。论文没有提供这五条逐残基比对轨迹，本表用 PDB 实体序号代理重编号，另按作者原号复核。

读[补表 S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC11533997.1/m-11-00938-sup2.xlsx) 第一工作表的实际行号，保留大小写。按[两侧版本与校验值](../../../docs/audit/pdb_regions.csv)读取每条链的 `_pdbx_poly_seq_scheme`，逐个核对有坐标的 Cα 原子在 `_atom_site` 中的作者号、实体序号和残基名称。两版映射全部相同。

| S1 行 | 编号 | 作者链 / 档案链 | 可配对 Cα / 实体长度 | 表列区间 | 由实体号换算到作者号 | SHIFT |
| ---: | --- | --- | ---: | --- | --- | ---: |
| 10298 | 4MMX | A / A | 924 / 959 | 566–571 | 566–571 | −1 |
| 10702 | 6VU3 | r / FB | 149 / 149 | 51–74 | 51–74 | +1 |
| 10711 | 6X6T | r / HB | 149 / 149 | 51–74 | 51–74 | +1 |
| 10639 | 6XDR | r / GB | 149 / 149 | 51–74 | 51–74 | +1 |
| 2245 | 6GZ3 | BJ / BA | 179 / 179 | 158–177 | 159–178 | −1 |

4MMX 未建模的部分都在目标区间之后。三条小写 r 链属于 S1 同一组 4231。

**为什么 6GZ3 要保留两种读法？** [图 9b 原图](https://pmc-oa-opendata.s3.amazonaws.com/PMC11533997.1/m-11-00938-fig9.jpg)标出的 His156、Phe159、Tyr165 按作者号三处全符，按实体号三处都不符。图中 153–180 的尾号也超过了实体长度 179。可确定图中使用作者号，仍不能由该图单独认定 S1 用号。

第 2.5 节的[式（1）](https://pmc-oa-opendata.s3.amazonaws.com/PMC11533997.1/m-11-00938-efd1.jpg)以原号与建议号之差的均值绝对值乘二、再加三，作为每端缓冲长度。假定 S1 的位移绝对值适用，本表五处均为每端 5 位。因此 4MMX 扩展为 561–576，三条 r 链为 46–79。6GZ3 按作者号解释 S1，延伸至链尾得 153–180，恰合图中范围。按实体号解释再换算则为 154–180。图示范围与核心警报范围不同有具体的可能解释，仍缺当时的逐项处理记录。

## 位移正负可以推到哪一步

[补充说明第 8 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC11533997.1/m-11-00938-sup1.pdf)只把 SHIFT 定义为平均预测位移。正文第 2.3 节与图 2 说明相隔至多三位的相邻警报可以合并。整数均值不保证逐位相同。式（1）内写原号 x 减建议号 y，但再取绝对值，无法单凭此式确定列的符号。

交叉核对 [ConKit v0.14.1 的输入顺序](https://www.conkit.org/en/latest/_modules/conkit/plot/modelvalidation.html)、[对齐解析与分段](https://www.conkit.org/en/latest/_modules/conkit/plot/tools.html)、[重新编号](https://www.conkit.org/en/latest/_modules/conkit/misc/renumbering_tools.html)和[建议号输出](https://www.conkit.org/en/latest/_modules/conkit/command_line/conkit_validate.html)。预测图为 A，档案图为 B，解析的字典以 B 号为键、A 号为值。分段函数 `split_into_congruos_blocks` 用原号减对应号。按这个约定，原 x 对应新 x − SHIFT，4MMX 和 6GZ3 是原 x 对新 x+1，三条 r 链是原 x 对新 x−1。

该分段函数只依赖位移有没有变化，反过来相减也会得到相同分段。未找到当年生成 S1 的汇总代码。另查全表以 1 开始的 118 行，109 行的 SHIFT 为负、9 行为正。若强行把均值逐位套用，并规定对应号必须从 1 起，无论按哪个方向都存在越界项。因此两个方向都应报告，无法仅据均值恢复模型逐位建议。

## 复核

在仓库根目录运行 `python -B -X utf8 propositions/H033-revision-direction/mapping/check.py --check`。缺原件时可加 `--fetch`，优先复用 H027 和早先修订审计的本地缓存，只向忽略目录 `data/raw/tier1_fulltext/H033/mapping/` 补入指纹一致的原件。代码页地址指向动态版本，校验失败须先查更新。脚本校验来源字节、文本定位、编号与两版档案、图中三处标签和表格。图像标注、公式及补充说明页由本次目视读取，脚本不作图像识别。
