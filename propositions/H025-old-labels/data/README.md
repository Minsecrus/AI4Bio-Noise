# H025 数据、历史版本与复算

2026 年 12 月 28 日。[研究结论](../README.md) · [原件摘要及地址](sources.csv) · [核对数](checks.csv) · [读取程序](../records.py) · [分析程序](../analyze.py)

## 怎样复算

在仓库根目录运行。第一条只读匿名小表。第二条逐个核对原件的 SHA-256，先重建 H024 的名单和后续证据，随后重建 H025。前两条只依赖 Python 3.10+ 标准库。绘图沿用 H016 的 Matplotlib 和字体。写结果时去掉 --check，写派生数据时另带 --source。原件缓存按 [H023](../../H023-known-sites/data/sources.csv)、[H024](../../H024-later-evidence/data/sources.csv) 和本目录清单的 file 列存放。校验针对所列快照，在线元数据如有更新须核对后再换版。

~~~powershell
python -B -X utf8 propositions/H025-old-labels/analyze.py --check
python -B -X utf8 propositions/H025-old-labels/analyze.py --source data/raw/tier1_fulltext --check
python -B -X utf8 -m unittest discover -s tests -p test_old_labels.py
python -B -X utf8 propositions/H025-old-labels/plot.py
~~~

没有新实验、模型训练或双人独立复核。只核对公开表、版本、日期和分数。没有更改正式文献池。全文、原始表、序列、位置对应关系保留在本地忽略缓存中。

## 历史记录能支持到哪一天

按相关论文引用、GEO、Europe PMC 的酵母和 m⁶A 题录及 bioRxiv 记录定向追查。历史优先权的两个界点分别是 2019 年 1 月 1 日和 EpiNano 正式发表日 2019 年 9 月 9 日。未作穷尽检索。

| 日期 | 公开资料和核对位置 | 能支持的判断 |
| --- | --- | --- |
| 2013-11-22 | [Schwartz 等](https://doi.org/10.1016/j.cell.2013.10.047)结果、图 1、表 S1 与 [GSE51583](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE51583) 的 CerPeaks | 原峰表与后来的模型评价表使用不同坐标含义。原文另说初筛有 3,294 个峰，其中 1,664 个符合依赖性条件。未核实更宽两组的完整位置名单。 |
| 2015-07-17 | [Bodi 等](https://doi.org/10.1371/journal.pone.0132090)正文及 S1–S4 Table 说明 | 附件列出基因及功能类别，不能逐位置裁决。 |
| 2019-01-21 | [Liu、Begik 等预印本](https://doi.org/10.1101/525741) v1、bioRxiv 版本记录、EpiNano [1 月](https://github.com/novoalab/EpiNano/tree/bba738aaa7351f5e4df1243f01f66cb661276565)与[8 月](https://github.com/novoalab/EpiNano/tree/01309f8699f72ee76925bb6a6c1f7bb823c9d96e)提交的目录和说明 | 预印本已登记。两个代码快照未辨认出图 3 六份酵母逐位置分数。预印本附件未取到，不能排除更早已有公开分数。提交日期也不能证明当时的访问权限。 |
| 2019-03-08、06-27、07-01 | Garcia-Campos 等[预印本](https://doi.org/10.1101/571679) v1、[期刊版](https://doi.org/10.1016/j.cell.2019.06.013)标注的在线发表日、[GSE122954](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE122954)公开日 | 用期刊版表 S4 和正文分组。三月版与期刊版附件是否一致尚未核实。 |
| 2019-06-07、07-30 | [GSE130104](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE130104)公开日及 [Bushkin 等](https://doi.org/10.1038/s41467-019-11232-7)正式发表日 | 现可取的 GEO 表与期刊 Supplementary Data 1 摘要完全相同，只作一批证据。公开日为系列元数据，不能单独证明文件从未更新。该团队与 EpiNano 作者表未见重叠，材料和处理不同，区域方法参考了 2013 年研究。 |
| 2019-09-09 | [EpiNano 期刊版](https://doi.org/10.1038/s41467-019-11713-9)图 3 源数据及 [GSE126213](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE126213)公开日 | 本次能逐点复算的来源为正式论文附带的分数。两种分类均未复原补表所报 7,198 个误报。2013 年参照用于评价。 |
| 2024-02-15 | [Shachar 等](https://doi.org/10.1186/s13059-024-03182-1)补表 S3 及方法 | 作者基于不同材料重新识别峰，再指认附近位置。与 2019 年 EpiNano 有共同作者。后续指认、亲本分数、其他批次区间各沿用 [H024 口径](../../H024-later-evidence/data/README.md)。 |
| 2026-12-28 | [H024 冻结记录](../../H024-later-evidence/data/freeze.sha256)及 [H025 方案](../protocol.md) | 206 个名单由本项目回顾性构建。H025 知道 H024 后续结果，关于同窗口选一个的扩展另在看到小样本比较后追加。 |

## 原件核对

1. **峰顶和旧标记**。2013 年 S1 的染色体和峰坐标与 GEO 单碱基 BED 区间的右端一一吻合。以此取得方向，与 H023 固定版本的模型作者参照按坐标和方向求交。交集 466 项恰为 S1 的 F 列距离为零的项。未把相差的 842 项逐个配成误注释。peak 表示同向原峰顶恰好重合，peak100 表示同向距任一原峰顶至多 100，near 从 H024 读取，指到旧标记的距离。100 是邻近检查距离。
2. **Garcia-Campos 表 S4**。用作者所述的同一来源参考和 H024 校验的方向核对表的 B、C、D、G 列。120,886 行对应 117,912 个不同的带方向位置，全部符合该表的 ACA 背景。W 列有 45,713 行有信心分组、410 行至少为 2，AB 列有 19 个非缺失直接测量数值。均按行计。模型源数据 61,163 项按方向统一后的五字符末位为 C、G、T 的各 18,382、18,611、24,170 个，无 A。另按完整位置和方向直接求交亦为零。这里仅描述公开文件的实有范围，不能据此推断所有模型版本的适用范围。
3. **Bushkin 窗口**。论文方法写明 sacCer3。沿用 [H024 参考核对](../../H024-later-evidence/data/README.md)，要求旧位置附近 51 字符在两参考唯一且完全相同，映射方向同步改变。按 NCBI R64 报告对应染色体名。没有逐字符核对作者当年用的 Ensembl 版本。以原位置唯一同向 S6 基因与 N 列系统名一致为主，方向依系统名第七字符 W/C。主口径含两端，6,507 个窗口的含端长度为 50 的倍数，其余 445 个照录。另算不含左端和放宽同基因要求两种对照。不能唯一对应的项目排除在相应比较以外。
4. **分数与强度**。按 D–F、H–J 复算均值及其比，与 G、K、L 全部核符。L ≥2 有 118 个窗口、117 个转录本，符合结果段计数及方法中基序分析门槛。方法定义依赖性时写的 L ≥1.75 则有 187 个。未把任一规则当成作者另外报告的 34 个高信心位置。反向均值差 L <1 有 2,677 个，L ≤0.5 有 6 个。higher 与 lower_all 分别要求一组三份都高于或都低于另一组三份，原表 1,019 和 310 个窗口满足。窗口表已筛选，无全范围充分测量证明。未把窗口内的位置都判成该信号来源。
5. **可比性**。17,123 个未标记高覆盖位置中，7,441 个同时满足唯一参考对应与唯一基因归属，其中 1,262 个在同向同基因公开窗口内。加上旧标记的 32 个窗口内位置，共涉及 901 个窗口。每个位置至多对应一个符合要求的窗口。多个位置共享同一观测，不能按独立证据累加。没有窗口的分数留空。原表已发表窗口之外是否获得足够测量仍未解决。

## 派生表读法

- [records.csv](records.csv) 按 H024 编号保留 17,281 个高覆盖位置的间隔 gap、野生型均分 wt_mean 和早期证据。region 为按首次遇到的编号重排的匿名窗口号，0 代表没有合格对应。ratio 是两组窗口均值比。window、twice、method、reverse_mean、half、higher、lower_all 为原始命中标志。未映射时的零只供存储。分析按 H024 的 r64 和 gene 同时有效确定 comparable，any_gene 只要求 r64。open_left 与 any_gene 均按两倍计算。[追踪表](../results/tracking.csv)将不可比较项留空，角色为保留、换出和补入，三组共 341 个位置。
- [arms.csv](../results/arms.csv) 列出每份名单及交集、差集的分母和命中。按间隔降序、编号升序。both 是 ge、gt 交集。先从全池排除该类，再取相同层名额。far 同时排除 near 和 peak100。no_strong 排除有两倍窗口者，mapped 再限制可比，no_window 排除全部已发表同基因窗口。各子集按剩余主候选数定名额。所有实算对照均无缺额。
- [changes.csv](../results/changes.csv) 中每层原名单 n 个，命中 h 个，换出 d 个。随机换出期望合计为 Σ(dh/n)，至少换出实得命中数的概率 tail 由层内超几何分布卷积得到。next_hits 按各层原名单外的前 d 个算。random_next 和 random_fixed 在原命中数减去期望换出数后，分别加 next_hits 和实际补回数。这个参照假设层内交换、各层独立。位置相关、分数排序和发表选择都限制其解释。没有用它推断因果效应或真假比例。
- [policies.csv](../results/policies.csv) 以旧标记统一加分或全部优先，和[名额分配表](../results/allocations.csv)逐项交叉核对。每种预算只使用已知旧资料排序，后续表用于计数。结果有选择性可见问题。
- [history.csv](../results/history.csv) 比较主名单及其子集和非主名单。control=both 要求非主名单也满足两种复算分类。先限可比范围，再去掉没有同层对照的层。expected 是逐层其他位置的比例乘以该层候选人数再加总。原人数、可比、匹配与命中分别列出。hit26、other109 是看到后续结果后分的组。
- [within.csv](../results/within.csv) 与 [windows.csv](../results/windows.csv) 比较有主候选的同一窗口。both 子集从两侧剔除不满足两种复算分类的主候选。has_hit 按结局筛选，限定位解读。[localization.csv](../results/localization.csv) 与 [picks.csv](../results/picks.csv) 再扩展到全部有竞争的窗口，先每窗选一，再在同一批位置上按相同总数自由选。random 为每窗等机会选一的期望，按窗口内命中比例求和。两个排序均以匿名编号打破同分。没有把按结局筛出的窗口用于政策主比较。
