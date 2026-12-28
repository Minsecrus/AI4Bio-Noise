# H031　哪些信息在审稿前就已经存在？

[回到结论](README.md) · [审稿逐项对照](data/review.csv) · [施引逐项核查](results/citing.csv) · [原件与复算](data/README.md)

页码均按 PDF 阅读器从 1 开始，不使用回信页脚的局部编号。下列时间只约束记录本身。首轮评论能证明审稿人当时看到了什么叙述，不能恢复已经缺失的表格版本。

## 三种日期

| 日期 | 可追溯的记录 | 不能推出的事 |
| --- | --- | --- |
| 2020-07-09、2023-01-07 | [发表工作簿](data/workbook.csv)内部创建与修改字段，UTC | 实验日期、内容冻结日期、首稿一定附了同一文件或公众已能下载 |
| 2023-02-19 | [审稿 PDF 第 1 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC10783433.1/JCB_202302048_review_history.pdf#page=1)记载投稿 | 全部已提交材料的清单 |
| 2023-04-05 | 第 2–5 页首轮决定与三份意见。编辑当轮未接收，允许大幅增补后重投 | 公众当时可读首稿或当天才想到这对关系 |
| 2023-06-01 | [日本神经学会 S-22-4，印刷 S112，PDF 第 117 页](https://www.neurology-jp.org/Journal/public_pdf/63_supplement_01.pdf#page=117)列 Iguchi 报告。摘要谈到 TDP-43 氨基端、两处磷酸化及降解，用 kinase B 指称激酶 | 摘要没有写 IKKβ 和 S92。不能据此给匿名激酶定名，也不知道当日口头报告的内容和文件上传日期 |
| 2023-10-16 | 第 6–20 页第一次修订。直接检测见第 10、15–16 页 | 实际检测日或公众最早能查阅的日子 |
| 2023-11-09、11-17、11-22 | 第 21–24 页是二轮决定和意见，第 1 页记二次修订，[论文 PDF 第 18 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC10783433.1/PMC10783433.1.pdf#page=18)记接受 | 往返文件没有附第二次逐条答复。不能假定评审的每个问题随后均由新增实验解决 |
| 2024-01-10 | [Crossref](https://api.crossref.org/works/10.1083/jcb.202302048)的在线发表日期，纸本期日为 2024-02-05 | 早期会议或私下已有材料的完整边界 |
| 2025-08-13 快照 | [七份 OmniPath 档案](data/archives.csv)里首次在所查快照见到 T8、S92 同引 SIGNOR 和 PMID 38197897 | 精确编目日、两组独立验证或研究者实际用过的训练版本 |
| 2026-12-10 | [AFDB 发行说明](https://ftp.ebi.ac.uk/pub/databases/alphafold/annotations/AlphaFold_Kinome/README.md)所列首次发行 | 以此后发图谱代替 2023 年首稿前的预测 |

**更早公开材料。** [检索式及返回编号](data/searches.csv)保留了两次主词组检索、一个发表日前检索和一个预印本检索。限制到 2024-01-09 前的查询只返回 [PMID 34502337](https://pmc.ncbi.nlm.nih.gov/articles/PMC8430939/)，其中 Ser92 出现在 BRF1 段。预印本查询的返回项 [PPR502594](https://doi.org/10.1101/2022.06.02.494603)摘要谈到 TBK1 和 optineurin。另查论文列明的 [20H03589](https://kaken.nii.ac.jp/ja/grant/KAKENHI-PROJECT-20H03589/) 和 [22K19506](https://kaken.nii.ac.jp/ja/grant/KAKENHI-PROJECT-22K19506/) 共五份年度报告，前者 2020–2022 年度、后者 2022–2023 年度。后者 2023 年度报告的公开日是 2024-12-25，已列正式论文。这些查询没有给出可重建首稿的记录。仅是有限检索，尤其不能排除其他异名、早期报告、付费材料和未公开数据。

## 首轮在争论什么

1. **已经提出了哪些配对？** 第 2 页审稿人一概述 S92、S180/183。第 3 页第 5 条讨论 T8 与 S92 的关系，第 4 页审稿人三明确提及 T8、S92 和针对 pS92 的抗体。第 3 页第 4 条质疑为什么选择 IKK，第 11 页的答复是补充引言中的理由。因此选择 IKK 本身早于这次补写，无法把修订后的选题解释倒填成首稿原文。
2. **什么证据使 S92 更值得查？** 第 3、12 页的往返表明 T8 存在不一致的功能线索。[终稿图 5B–G](https://pmc.ncbi.nlm.nih.gov/articles/PMC10783433/#fig5)中 S92D 蛋白量降低，转录本升高，周转更快。图 5L–M 中 T8A 和 S92A 两种背景均未检出 WT 与 SA 两组间的显著差异，S180/183 联合替换背景下仍有差异。组间未显著不能作为等效检验，也不能替代跨背景的交互项。替换所见的功能差异本身也不能认定由哪种酶直接催化。
3. **补做的直接比较留下了什么？** 第 3 页第 3 条要求区分细胞影响与直接作用。第 6 页列主要新增实验，第 7 页列新加图 7F–L，第 10 页回复 1-3 明说按建议做了直接比较，第 23 页审稿人一把体外结果列为新增证据。第 15 页审稿人一小问题 5 的答复说明 pS180 未检出、pT8 类似。作者对 S180 作了更强的否定解释。本项只记录所述条件下的未检出，因未找到足以限定这两项检出能力的资料。
4. **哪些内容在成稿中不再并列？** [回复第 16 页顶部](https://pmc-oa-opendata.s3.amazonaws.com/PMC10783433.1/JCB_202302048_review_history.pdf#page=16)从左到右有 IKKβ、TDP-43、pS92、pT8、pS180 五组。最右两组的名称在图像里，仅搜 PDF 正文可能遗漏。[成稿第 10 页图 7L](https://pmc-oa-opendata.s3.amazonaws.com/PMC10783433.1/PMC10783433.1.pdf#page=10)与所附 [SourceData F7 右下角 L](https://pmc-oa-opendata.s3.amazonaws.com/PMC10783433.1/JCB_202302048_SourceDataF7.pdf)只呈现前三类。按图标、图注和作者答复核对，没有从像素重新定量，未把不同版面的图片认作独立重复。第 15 页还提到旧版 S2 已移除，不能将回复图等同于旧 S2。[终稿 S2](https://pmc.ncbi.nlm.nih.gov/articles/PMC10783433/#figS2)讲的是 Neuro2a 内源总蛋白。
5. **哪些措辞还可能被读得过强？** [结果段](https://pmc.ncbi.nlm.nih.gov/articles/PMC10783433/#fig4)把 T8、S92、S180 列作候选，把 S183 单修饰列为两组均可见。第 14 页讨论中又把三处并列归于 IKKβ。明确报告直接体外作用的句子点名 S92。摘出讨论的一句、或只读图 4D，会把依赖性、直接催化和功能后果合成一层。
6. **细胞和人体的外推。** 第 13 页回复 1-6-1 提到免疫细胞化学灵敏度，第 19 页回复指出免疫印迹与免疫荧光适用性可能不同。图 6A–F 报告的细胞阳性率来自成像，图注只给计数超过 100。两种读数不能直接合并。第 17 页回复 2-4 增加组织分型比例。第 24 页仍涉及自发荧光和小鼠样本量，终稿图 10E 每组 n = 3。图 8 只报告组织中的免疫反应，无法确认信号来自哪种激酶。患者汇总的限制另见[整数反例](results/constructions.csv)。

[逐项审稿表](data/review.csv)将首轮评审一第 4、6 条等拆成子项，按 30 项首轮和 5 项二轮整理。相同实验可能同时回答不同审稿人，行数不能作为独立新增实验数或审稿成效估计。表中图号对应发表版。

## 记录沿途保留了什么

[接口文档](https://signor.uniroma2.it/APIs.php)提供列顺序。[按 Q13148 下载的记录](https://signor.uniroma2.it/getData.php?organism=9606&id=Q13148)有两行符合 O14920 → Q13148 且机制为磷酸化，两条 DIRECT 均为 t。它们的引用句都来自研究摘要中功能性表述，引用句只提 T8 与 S92，未给两处各自的体外判读。[手册](https://signor.uniroma2.it/documentation)的机制表、Direct 及可接受证据一节分别规定机制约束、是否有中间环节、文献证据要求。可接受的材料还包括综述讨论。不能把数据库分数 0.2 当作 20% 的直接催化概率。

[PhosphoSIGNOR](https://signor.uniroma2.it/PhosphoSIGNOR/results/entity.php?ID=Q13148&role=substrate)保留相同的两个 SIGNOR 标识。新版 OmniPath 保留两处位置、激酶和引用来源。不能把不同界面和不同汇编层次累加为多次生物学支持。从 H029 的旧表共有位置出发会选择 S92 而漏掉 T8，另按 AFK 的公开可评分位置出发也会漏掉 T8。两个筛选条件各自都足以产生这种遗漏，数据未给出 AFK 缺这行的具体原因。

## 施引核查

沿 [Europe PMC 施引快照](https://www.ebi.ac.uk/europepmc/webservices/rest/MED/38197897/citations?format=json&pageSize=1000)逐项回查，共 20 条。对 14 条有 JATS 正文的记录，查引文锚点和与 IKK 及位点有关的上下文。另 6 条只据摘要核查。经 [bioRxiv 的发表链接](https://api.biorxiv.org/details/biorxiv/10.1101/2024.03.16.585334)合并 PPR822925 与 42178983 后，剩 19 条发表链。只有摘要的 6 条中，去掉这条预印本，尚有 5 条未核到同链期刊正文。所有分类和定位保存在[逐项核查表](results/citing.csv)。

- [2024 年 JCB 评论](https://pmc.ncbi.nlm.nih.gov/articles/PMC10806854/)区分了三处依赖性信号和直接实验的 S92。[2025 年综述](https://pmc.ncbi.nlm.nih.gov/articles/PMC12063406/)在 IKKβ 小节也保留这一层次，另有段落把 S183 并列进去。[另一篇综述](https://pmc.ncbi.nlm.nih.gov/articles/PMC12706141/)在表中单列 S92 抗体的重组体系。三者都回指原研究。
- [2025 年激酶综述](https://pmc.ncbi.nlm.nih.gov/articles/PMC12056177/)将 T8 和 S92 一起写入小鼠背景。原论文图 10C 展示 pS92，未见同一面板给出 T8 检测。[2026 年综述](https://pmc.ncbi.nlm.nih.gov/articles/PMC13028736/)还讨论两处的功能。不能据此补出小鼠 T8 直接证据。
- [PhosLLPS 论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC12686406/)的[表 S6 第 7–8 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC12686406.1/42004_2025_1773_MOESM2_ESM.pdf#page=7)列出 49 个位置。T8、S92、S180、S183 的预测类别均为 func，表中 prob 分别为 0.8002、0.8501、0.9431、0.9421。模型预测该位点对液液相分离的调节功能，未区分 IKKβ 与其他酶。表 S6 的输出不能用来决定审稿回复中哪个检测应当阳性。

额外的位点异名检索返回 14 条，作为题名和摘要线索保留，未把会议合辑逐篇拆开。不能将 20 条施引记录解释为穷尽全部施引文献，也不能将未获独立裁决写成证伪。
