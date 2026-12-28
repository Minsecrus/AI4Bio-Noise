# H027 数据口径与复算

2026 年 12 月 28 日整理的公开资料快照。这里记录项目复算的来源和边界。正式文献池、双人抽取和人工核验状态均未改动。[分析计划](../protocol.md)区分事前规则和事后追加。[原件清单](sources.csv)记录 114 个实际输入文件的地址、长度和 SHA-256。原件只保存在本地忽略目录 `data/raw/tier1_fulltext/H027/`。

## 从哪几份材料得到实验分类和模型分类

- [Al-Masri、Trozzi 等，2023](https://doi.org/10.1093/bioadv/vbad129)于 9 月 15 日发表。按[作者仓库固定版本](https://github.com/Harmonic-Discovery/AF2-kinase-conformational-landscape/tree/3820e80f0dcbc3795054164d26fabe33d8a04a87/inputs)的 `AF_metadata.csv` 取人类，以 UniProt 号对应 `alphafold_predictions.csv` 的 `AF-编号-F1-model_v2`。使用作者以 Kinformation 给出的 Class，未重新预测。465 个人类条目中保留四类 449 个。另取 `PDB_predictions.csv` 的实验结构分类，按 PDB 号和区分大小写的作者链名对应。该表是第二套分类的来源。
- [KLIFS 的结构分类与 85 个标准位置](https://doi.org/10.1093/nar/gkv1082)、[数据库更新与接口](https://doi.org/10.1093/nar/gkaa895)。从 [API v2](https://klifs.net/swagger_v2/) 的人类目录取 555 个激酶编号，每 35 个请求一次结构注释，330 个有记录。共 14,177 行、6,974 个 PDB 号。同一链可有多个替代构象。要求 UniProt 号在人类目录中只对应一个激酶编号，剔除有维护警告的行。取 αC 和 DFG 的 in 或 out，按此顺序拼成 CIDI、CIDO、CODI、CODO。排除缺省、其他和中间状态。KLIFS 使用自己的规则和分类方法，不能视为无误的独立人工真值。
- [RCSB Data API](https://data.rcsb.org/index.html) 按 PDB 号排序，每 150 个查一次，6,934 个有返回。以 `sources.csv` 的 `entry_ids` 为 POST 变量，GraphQL 查询在 [sources.py](../sources.py) 的 QUERY 和 MAP_QUERY。检查链的 UniProt 引用唯一且对应、仅 X 射线衍射、分辨率单值且不差于 2.5 Å、有主文献 DOI 或 PubMed 号。优先用小写 DOI，将能唯一对应的 PubMed 号并回 DOI。标识来自当前记录，不保证在结构刚公开时已经存在。
- [筛选计数](checks.csv)按处理顺序记录首次排除原因。无唯一激酶或模型 1,495 行，维护警告或状态不明 845 行，无 RCSB 条目 83 行，方法或分辨率不符 3,409 行，无论文标识 1,421 行，链身份不符 84 行。同蛋白同条目的合格行分类不一致时整组排除，涉及 30 组、90 行。最后 6,750 行合并成 3,285 个蛋白与条目的组合，含 3,282 个 PDB 号、202 种蛋白。链、替代构象、多个晶体条目均不自动算独立复现。

## 跟踪哪些记录

[records.csv](records.csv) 的一行对应一个蛋白与一个结构条目。最早首次公开日为 1995 年 2 月 27 日，最晚为 2026 年 11 月 4 日。这是本批可用记录的范围。当前条目的坐标或分类可能经过修订，不能将今天可查的版本等同于当时的版本。

| 字段 | 含义 |
| --- | --- |
| protein、gene、kinase | UniProt 号、基因名、KLIFS 激酶编号。分析按第一个字段分组 |
| model、state | 作者的 AF DB v2 预测分类与 KLIFS 对实验结构的分类 |
| pdb、released、paper | PDB 号、首次公开日和主论文标识。论文数按不同标识计，同一论文可支持两个状态 |
| resolution、mutation | RCSB 分辨率，单位 Å。合格链中任一有突变说明记 1，空白记 0。空白并不保证天然序列 |
| chain、klifs、quality | 作者链名集合、构成该条目的合格 KLIFS 记录号集合及其中最低质量分。两列集合分别排序，不能逐位对应 |
| other | 作者对同一实验链的分类，保留链名。无匹配留空，中间态 wcd 保留在分类交叉表中 |

历史结构 2,741 条，后期 544 条。每种蛋白先收集历史主论文集合，再剔除后期与之重合的票。后期只对已有记录计数，不把缺席当成阴性。若主论文相同，实验条件仍可能不同。若主论文不同，也未核实作者、样品和原始观测完全独立。历史票数、后期资料和 AF 的真实训练来源是三个不同对象。

[states.csv](../results/states.csv)列出可比较的 91 种蛋白各四种状态及其后期 PDB 号。[pairs.csv](../results/pairs.csv)每个方案单列，分歧为 1，比较方向取少数减多数。所有分歧率都按配对蛋白等权。只有少数一侧不一致记 +1，只有多数一侧不一致记 −1，两侧都不一致记 0。符号检验忽略 0。逐一删除时不重新选择其他蛋白。固定标签重排逐种统计不同的分配，保留每类预测的总数，无随机模拟。后期加严门槛时重新检查该状态是否有合格论文，历史分类保持原样。粗分 DFG 先合并主样本的四类再计票，不恢复已排除条目。

**看过结果后追加**的 [分类交叉表](../results/classifiers.csv)按蛋白条目内的链名去重，共 3,416 条链。第二分类中 107 条为中间态。在 [agreement](../results/agreement.csv) 中，仅保留有匹配且能匹配的链全部一致的历史条目。后期仍排除完整历史中已用过的该蛋白论文。[fractional](../results/fractional.csv) 把一篇历史论文的票在它支持的不同状态间等分。[groups](../results/groups.csv) 中，主分析蛋白只要在合格记录中共用过论文就相连，传递合并后按组内方向之和取正负或零。

## 局部数据与试改结果是两类证据

1. [验证报告的计算原理](https://doi.org/10.1016/j.str.2017.01.004)说明 RSRZ 衡量相对同类残基和近似分辨率的局部密度拟合，RSCC 是局部实空间相关。选两侧分辨率最好的代表，按最小 KLIFS 记录号找对应链。对 KLIFS 的 85 位索引跳过缺位，用其 MOL2 文件的子结构编号核对位置 17、24、81、82 和对应残基类型。按作者链与编号、无插入码、模型 1 取 [wwPDB 验证报告示例](https://files.wwpdb.org/pub/pdb/validation_reports/a2/8a27/8a27_validation.xml.gz)。替代构象取最高 RSRZ 及最低 RSCC，两者未必来自同一替代构象。[validation.csv](validation.csv) 的 n 为同位记录数。20 个代表各查四处，按本次规则 RSRZ 严格大于 2 记超线。仅用于评估代表条目的局部拟合，未比较替代模型的拟合。
2. [错位研究](https://doi.org/10.1107/S2052252524009114)正文图 5 附近给出试改后的改善数，[fit.csv](fit.csv)另算未改善数。两类实验的局部拟合指标不同。未把这些例数与条目数、S1 行数或去重后的错位数混用。5C1V 在正文图 11 里，S1 的 PDB 号未包含它。
3. [折叠切换研究](https://doi.org/10.1038/s41467-024-51801-z)的补充数据 1，工作表 1a 的 A、B 列给出 [92 对链名](folds.csv)。第 45 行为 5C1V 的 A 和 B 链。与错位 S1 的 B 列条目标识、H 列区间对应，保留[全部 9 行同条目记录](crosswalk.csv)。另按[作者区间文件](https://github.com/ncbi/AF2_benchmark/blob/876ca82596842402b363076a35b23932fd2667fe/SPEACH_AF/SPEACH_AF_contacts/range_fs_pairs_all.txt)的 range 栏读取实验链区间。pred 栏另存作参考，未当作 S1 编号。RCSB 的 `auth_to_entity_poly_seq_mapping` 将作者编号换成从 1 起算的实体位置，要求区间完整连续。交集取两端均含的整数位置数。不同链留空，无重叠记 0。S1 原文第 2.1 节说明重新编号，逐条内部映射未知。这里只比较两种解读，没有直接复原原工具的比对。
4. 以上材料来自不同研究，不能把激酶比较的 10 对接到错位研究的试改结果上。两端都缺逐项裁决的情况保留为未决。

## 在仓库根目录复算

```powershell
python -B -X utf8 propositions/H027-rare-states/analyze.py --check
python -B -X utf8 -m unittest discover -s tests -p test_rare_states.py
python -B -X utf8 propositions/H027-rare-states/analyze.py --check --verify-local
python -B -X utf8 propositions/H027-rare-states/plot.py
```

前两条仅用标准库和仓库中的小表。第三条从本机缓存重提所有输入并逐表校验，空缓存可加 `--fetch` 取回缺件。接口会更新，原件内容、行序或字节指纹变化都会报差异。保留当前快照时不要传 `--extract`，它会用缓存重新生成数据和结果。无参数运行重算结果表。最后一条重绘配对图，需 Matplotlib 和 [H016](../../H016-audit-budget/plot.py) 支持的中文字体。
