# 从 1,689 这个总数能追到谁？

核查日为 2026-12-28。在以下公开材料中，**没有找到能够逐行指认删留决定的记录**。没有可连接的候选身份，独立命中数就必须留空。[原件、范围和校验值](data/sources.csv) · [测量方案](protocol.md)

## 原论文实际排除了哪些解释

Google DeepMind 在 [12 月 10 日发布页](https://deepmind.google/blog/alphafold-kinome-mapping-the-internal-wiring-of-the-cell/)链接了[论文 PDF](https://storage.googleapis.com/deepmind-media/DeepMind.com/Blog/alphafold-kinome-mapping-the-internal-wiring-of-the-cell/Structure-based%20prediction%20of%20kinase%20signalling%20across%20evolution.pdf)和 [bioRxiv v1 全文](https://www.biorxiv.org/content/10.64898/2026.12.10.772706v1.full)。bioRxiv 元数据将 v1 登记为 12 月 11 日。两处的 210,592、1,689 和 208,903 相同。

| 原件位置 | 可以确认 | 尚缺什么 |
| --- | --- | --- |
| 第 4–5 页，图 2b | 从已知正例出发，换同组不同家族激酶、换不同组激酶，或换另一种蛋白上的位点。作者说同家族激酶不充当负例。正例另有自训练筛选。 | 三路各有多少候选、何时去重、采样权重、各路删掉几条、跨训练分块是否复用。 |
| 第 13 页附图 1d | Gemini 参考数据库和文献，评估关系合理性及负标签可信程度。图示保留可信度至少为 High 的负标签。计数对象是构造的配对候选。 | 没有证实 1,689 是去重后的生物学关系数、底物数或位点数。也缺每项理由和审核日期。排除怀疑对象不等于改标为正。 |
| 第 5、11–12、23–24 页，图 2c、表 1、公式 6–7 | 人类测试集 617 个位点、935 个已验证正配对，每个位点评 372 种激酶。按作者说明，测试位点及近同源片段已从训练、自训练及候选负例审核阶段排除。auCDF 按正配对积分，图 2c 的重抽样按位点聚类。 | 因而不能把 935 当作审核命中数。617 × 372 = 229,524 是测试打分数，也不能当作 210,592 的候选全集。 |
| 第 13、17 页，附图 1a–c | 另一组 250 个位置、545 个配对用于推断时重排，作者声明没有 AFK 训练位点。冻结 2023 年前的背景资料、去标识等细节属于这项重排。 | 未说明此组在筛除前是否出现过。不能把冻结日期、具体 Gemini 版本、去标识保证或排序检验移到 1d。 |
| 第 6–8、17–18、22 页 | 裂殖酵母验证是另一个物种的零样本研究。人类 PANK4 案例是事后查到旧文献的正对照，作者说其不在训练分区。 | 没有与筛除日志的对应。最终没参加训练也可能因为从未抽到或事先留出。 |
| 第 24 页 | 资源声明列出预测、概率、排名、元数据和信任分档。完整方法、代码和权重待最终同行评议发表。 | 声明没有承诺届时也会给出完整候选及审核日志。重新抽样不能保证还原原来哪 1,689 条。 |

[H028 图 2c 复算](../H028-conditions/results/kinome_ablations.csv)给出的约 −5.68% 是省去筛选相对完整模型的变化。论文第 12 页还分别定义了留出基准的排序分数和图谱的校准概率排序。本文按后者做档案核对，不用它反推前者的原始名次。

## 公开渠道的实际覆盖

- PDF 无嵌入附件。复查 bioRxiv 全文、图表及补件路径返回的 HTML，没有找到通往筛选表的链接。早先有请求返回 429，后续成功读到 v1 全文等页面。[Europe PMC 索引](https://europepmc.org/article/PPR/PPR1390938)的 hasSuppl、hasData 均为 N，Crossref 关系表为空。这些属于索引证据。
- [AFDB 原始目录](https://ftp.ebi.ac.uk/pub/databases/alphafold/annotations/AlphaFold_Kinome/)有 README、许可证及六个物种目录。每种只有一份激酶元数据和一份位点评分。逐份读完元数据，读各评分文件的前 262,144 字节并舍去截断行，共检查 428 个完整位点、75,847 个分数。每行 JSON 的键集均与对应物种的全部激酶吻合。人类文件另做[全表核查](data/coverage.csv)。[各物种计数](data/release.csv) · [实际表头及接口字段](data/fields.csv)
- [数据说明](https://ftp.ebi.ac.uk/pub/databases/alphafold/annotations/AlphaFold_Kinome/README.md)中的全量未过滤矩阵指各位点对所有激酶的**预测**。位点表十列、激酶表七列，可识别位置、序列校验值和预测。没有训练正负标签、候选抽样、筛选决定或审核理由。[API 定义](https://alphafold.ebi.ac.uk/api/openapi.json)中五个相关路径也没有这些字段。检索网站还可能缺少部分异构体与版本变更的底物。
- 论文引用的 [Science Skills 文件树](https://github.com/google-deepmind/science-skills/tree/370f8f33e5bb27dffe8289ea9bdec436686613ce)有 362 条路径，递归结果没有截断。未见 Kinome 日志路径。该工具集和用它得出的审核输出是两份资料。
- 在 [GitHub](https://github.com/google-deepmind) 仓库检索中，组织内 kinome 返回 0 项，跨组织精确短语 AlphaFold Kinome 返回 11 项。查 [DataCite](https://api.datacite.org/dois?query=%22AlphaFold%20Kinome%22&page%5Bsize%5D=100) 和 [Zenodo](https://zenodo.org/api/records?q=%22AlphaFold%20Kinome%22) 同一短语的返回页，分别 49 和 15 条，含版本重复和无关条目，创建者栏未见 Basu。另查论文标题及 Figshare 的 resource_doi。检索范围是所列快照的元数据与官方公开路径，没有逐一解包第三方仓库，也不覆盖未索引资源。无法据此断言全网均无名单。

## 什么证据会改变结论

令 D 为被删的 1,689 条候选，Y 为指定条件下是否为真实关系。当前看到 |D| 和两种训练处理各自在另一批对象上的表现。固定训练输入、审核决定、模型输出和测试标签，给未裁决的 D 中任意 t 条赋真，余下赋假，现有汇总均不随之改变。在只使用这些汇总、没有额外真值约束的条件下，**t 可以取 0 至 1,689 的每个整数**。这是一条逻辑界限，没有给各个数赋概率。改变难例比例、重复权重和标签质量都可能影响模型。

最先需要的是带版本的候选清单，至少有稳定候选 ID、物种、激酶、底物、残基和一基坐标、序列版本、构造类别、训练分区、重复或权重、取舍及日期。若只能公布样本，需要两组已知的抽样概率。下一步按同一判据盲核两组，分开已读文献、事后新证据、明确反证及未决。等量随机删除和按类别等量删除的重训可以测筛选策略的附加收益。即使策略优于随机，仍需独立真值来估计错标数量。
