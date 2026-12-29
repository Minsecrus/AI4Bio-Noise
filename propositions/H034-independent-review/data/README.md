# H034 数据出处与复核

[研究结果](../README.md) · [判断条件](../protocol.md) · [文件清单](sources.csv) · [复算](../analyze.py) · [留出检验](../heldout/README.md) · [五人比较](../five/README.md)

## 资料入口

本项目只核阅公开去标识化标签、预测、文献和标注记录，未下载影像、运行外部模型、识别或联系任何受试者。保留汇总统计和文件指纹。各原件由相应提供者发布。

1. **旧资料。** 数据由 NIH Clinical Center 提供。[NIH 下载入口](https://nihcc.app.box.com/v/ChestXray-NIHCC)。Wang X, Peng Y, Lu L, Lu Z, Bagheri M, Summers RM. [ChestX-ray8: Hospital-scale Chest X-ray Database and Benchmarks on Weakly-Supervised Classification and Localization of Common Thorax Diseases](https://doi.org/10.1109/CVPR.2017.369). IEEE CVPR, 2017, 3462–3471。另见[相应论文存档](https://arxiv.org/abs/1705.02315)。该工作说明从报告提取标签的来源，实际 14 列版本另由实验仓库确定。
2. **带编号的预测。** Zech J. [reproduce-chexnet](https://github.com/jrzech/reproduce-chexnet/tree/7b9d3559c5464fb723cdeb7ace558e910934269b), 2018。[旧标签](https://github.com/jrzech/reproduce-chexnet/blob/7b9d3559c5464fb723cdeb7ace558e910934269b/nih_labels.csv) · [留出分数](https://github.com/jrzech/reproduce-chexnet/blob/7b9d3559c5464fb723cdeb7ace558e910934269b/pretrained/preds.csv) · [作者对版本的回复](https://github.com/jrzech/reproduce-chexnet/issues/2)。2018 年 7 月 3 日作者写明使用当时可得的一版旧表，原文日期为 `11/10/2017`，保留原写法。[2022 年更新说明](https://github.com/jrzech/reproduce-chexnet/tree/a011a9ab108cb03a533aeab52dc934b02a823ac8)区分了重训输出与保留的旧分数。
3. **独立复读。** Majkowska A, Mittal S, Steiner DF, Reicher JJ, McKinney SM, Duggan GE, Eswaran K, Cameron Chen PH, Liu Y, Kalidindi SR, Ding A, Corrado GS, Tse D, Shetty S. [Chest Radiograph Interpretation with Deep Learning Models: Assessment with Radiologist-adjudicated Reference Standards and Population-adjusted Evaluation](https://doi.org/10.1148/radiol.2019191293). Radiology，2019 年 12 月 3 日在线。[作者页](https://research.google/pubs/chest-radiograph-interpretation-with-deep-learning-models-assessment-with-radiologist-adjudicated-reference-standards-and-population-adjusted-evaluation/) · [发布方四征象说明](https://docs.cloud.google.com/healthcare-api/docs/resources/public-datasets/nih-chest#additional_labels)。按说明，测试每张由 11 位认证放射科医生中抽三人，验证从 13 位含住院医师的读者中抽三人。不能假设两部分的判读过程完全同质。原始读者票可有不确定意见，本文只用最终列。
4. **实际使用的复核文件。** 官方下载入口要求填表。这里使用 TorchXRayVision 仓库已公开的[测试表](https://github.com/mlmed/torchxrayvision/blob/5217ae7cf2b2becabefe71d7726217977e50e046/scripts/CrossReferenceWithNIH/test_labels.csv.zip)和[验证表](https://github.com/mlmed/torchxrayvision/blob/5217ae7cf2b2becabefe71d7726217977e50e046/scripts/CrossReferenceWithNIH/validation_labels.csv.zip)，提交日期为 2020 年 5 月 15 日。对照[同库后来合并文件](https://github.com/mlmed/torchxrayvision/blob/8ef884614164d54e2660947241ab0276b29526e9/torchxrayvision/data/google2019_nih-chest-xray-labels.csv.gz)，按编号逐格相同。留出检验当时只用了同一库的两个副本。后续[五人研究](../five/README.md)已从发布方取得两张四征象分表，解析出的所有行、列、顺序均与上述归档相同。复核测试表的 1,962 与论文和说明一致，验证表的 2,414 比说明多两张，不能擅删。下节列出进一步对照原刊图表的结果。
5. **第二套人工标注。** [RSNA–STR 2018 下载页](https://www.rsna.org/artificial-intelligence/ai-image-challenge/rsna-pneumonia-detection-challenge-2018) · [归属及使用条件](https://www.rsna.org/-/media/files/rsna/education/ai-resources-and-training/ai-image-challenge/pneumonia-detection-challenge-terms-of-use-and-attribution.pdf)。Shih G, Wu CC, Halabi SS, Kohli MD, Prevedello LM, Cook TS, Sharma A, Amorosa JK, Arteaga V, Galperin-Aizenberg M, Gill RR, Godoy MCB, Hobbs S, Jeudy J, Laroia A, Shah PN, Vummidi D, Yaddanapudi K, Stein A. [Augmenting the National Institutes of Health Chest Radiograph Dataset with Expert Annotations of Possible Pneumonia](https://doi.org/10.1148/ryai.2019180041). Radiology: Artificial Intelligence，2019 年 1 月 30 日。该数据的使用还应遵循发布方归属与不识别、不联系个人的条件。

## 原刊与归档表能否对上

在[留出检验](../heldout/README.md)中另核原刊正文。这些页面直接引自期刊，未增加本地清单的 34 份存档。[复算程序](../heldout/analyze.py)的 `check_paper` 对照下列图表抄录的计数。原刊研究另有一套印度影像和自己的深度模型，此处只核 ChestX-ray14 复核数据。排序用 Zech 的模型。

- [第 423 页，图 1B](https://pubs.rsna.org/doi/pdf/10.1148/radiol.2019191293#page=3)显示，ChestX-ray14 原测试部分 25,596 张中随机抽取 2,000 张，经技术质量及复核完整性筛选保留 1,962 张、860 人。存档复现人数和气胸、结节或肿块、气腔阴影、骨折四列阳性总数 195、295、1,135、72。原库的疾病构成和两套测试划分的交集限制外推。
- [第 426 页，表 2](https://pubs.rsna.org/doi/pdf/10.1148/radiol.2019191293#page=6)以复核资料自带的 NIH 标签对照最终判读。按已标 YES、已标 NO、未标 YES、未标 NO 排列，全 1,962 张中气胸为 97、103、98、1,664，结节或肿块为 134、103、161、1,564。两张四格表逐格一致。正式检验的 408 张取 Zech 版旧标签，不能混用。
- [第 423 页，读片方法](https://pubs.rsna.org/doi/pdf/10.1148/radiol.2019191293#page=3)把这两种征象的不确定意见计入阳性。正式表只有 YES、NO，无法按逐张确定性拆开。第 424 页写明测试片还有四名独立读者，均未参加裁决。官方另列 `four_findings_expert_labels/individual_readers.csv`，后续取得该文件，每片只有二至三名不同读者，无法从中识别四名独立对照。另一项研究含 810 张，读者和任务设计不同。
- **读者角色有待核实。** [Cohen 等 2020 年论文第 137 页脚注 1](https://proceedings.mlr.press/v121/cohen20a/cohen20a.pdf#page=2)用同名文件计算三名读者未达全票一致的比例。不能仅凭文件名把它认作上述四名独立对照的逐项意见。应核对文件版本、测试覆盖、每片票数、读者编号数和角色说明。若只含参与裁决的三人，可研究读者间分歧，不能用来估计独立于裁决者的人工基线。
- [2026 年 12 月 21 日一篇预印本的补充说明 5](https://arxiv.org/pdf/2612.35396#page=39)报告其取得的 1,962 张逐读者表中有 22 张仅两条读片记录，其余按 11 人中抽三人计。作者将这些读者视为参与裁决者。与上一条合看，更应避免把此文件作为独立对照。本次对官方文件核得相同的 22 张。这些影像都有最终裁决。另有三张存在重复读者编号，详见下文。

## 五名读者的资料能对上多少片

**现已按编号查实，810 张中 188 张、118 人有模型分数。** [发布方的全征象说明](https://docs.cloud.google.com/healthcare-api/docs/resources/public-datasets/nih-chest#all_findings_expert_labels)另列 `all_findings_expert_labels/test_individual_readers.csv`，810 张、五名读者、4,050 行，三人多数票与另外两人分开。它与上述四征象复核的读者设计不同。[Nabulsi 等 2021 年原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC8410908/)的评估集方法还要求排除未满 18 岁者和前后位片。原文从最初抽取的 2,000 张说起，发布说明则将 810 张描述为 1,962 张的后前位子集。以下用本地 1,962 张逐条核对，按影像的记录年龄筛选。

| 筛选条件 | 影像 | 人数 | 女性影像 | 年龄中位数 | 有 Zech 留出分数 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 后前位（PA） | 836 | 552 | — | — | 190 |
| PA 且年龄 ≥ 18 | 813 | 533 | 375 | 50 | 188 |
| PA 且年龄 > 18，另作反例 | 810 | 531 | 374 | 50 | 187 |
| 原文 CXR-14 测试列 | 810 | 532 | 375 | 49.5 | 原文未列 |
| [五人表逐片连接](../five/results/cohorts.csv) | 810 | 532 | 375 | 49.5 | **188** |

**去掉 18 岁也会凑到 810 张，但其余三项都不符。** 若 813 张中只是多出三张，其他字段不变，为保留 375 张女性影像，三张都须是男性。533 人要剩 532 人，必须恰好删光一位患者在本组的记录。813 张中有 406 张年龄不超过 49 岁，407 张至少 50 岁。要使第 405、406 个年龄为 49、50，还须恰删一张较年轻、两张较年长的片。两端四分位数在这些删法下均保持原文的 36、60。

按患者逐组累计组合数，[符合上述数量条件的删法](../heldout/results/reader_scope.csv)有 2,071,875 种。能对上留出分数的片可剩 185、186、187、188 张，四种都能达到。**185–188 是条件范围。** 不同选择机制、原 2,000 张和 1,962 张间的成员差异或元数据变化都会使它失效。删法数不能当作后验概率。**实查 810 张是 813 张的真子集。** 多出的三张来自三个不同的人，都是男性影像，均属于模型训练组。三人中两人另有影像保留。各行年龄与训练表去掉前导零和年单位后相符。仅凭这些记录不能确定排除原因。

## 五人表的来源与交叉核对

**归属**　NIH Clinical Center 提供原始资料。[发布方说明和下载入口](https://docs.cloud.google.com/healthcare-api/docs/resources/public-datasets/nih-chest#all_findings_expert_labels)指定引用 Zaid Nabulsi, Andrew Sellergren, Shahar Jamshy, Charles Lau, Eddie Santos, Atilla P. Kiraly, Wenxing Ye, Jie Yang, Sahar Kazemzadeh, Jin Yu, Raju Kalidindi, Mozziyar Etemadi, Florencia Garcia Vicente, David Melnick, Greg S. Corrado, Lily Peng, Krish Eswaran, Daniel Tse, Neeral Beladia, Yun Liu, Po-Hsuan Cameron Chen, Shravya Shetty. [Deep Learning for Distinguishing Normal versus Abnormal Chest Radiographs and Generalization to Two Unseen Diseases Tuberculosis and COVID-19](https://doi.org/10.1038/s41598-021-93967-2). Scientific Reports, 2021。此处按发布方的引用格式列名，正式刊文作者信息见 DOI。[全文与补充材料](https://pmc.ncbi.nlm.nih.gov/articles/PMC8410908/)。

- **官方版与早期副本。** 通过发布方表单取得官方入口。仅取标签、说明及对象清单。[19 份新增文件的指纹](../five/sources.csv)中 `g-` 开头为官方文件，实际对象将目录名与文件名用下划线连在一起。与[2021 年 9 月 1 日公开提交](https://github.com/iachas/nih-chest-xray-labels/tree/e5597f2abc6c8dcb0fb6e4884720cd5965e2ddd4)比对，两张全征象 CSV 字节完全相同。另两份说明和三张四征象 CSV 只有文件末尾换行差别。核验对象清单的大小和校验值、归档提交中的文件以及原 34 份快照。清单 catalog.json 由 Cloud Storage 的 objects.list 取得，前缀取下载目录相对路径，末尾不带斜线。动态清单将来可能变化。
- **读者和计票。** 原文讨论段说发布三位读者的 2,430 份判断，方法段还另列两名独立对照。实际文件由同一五人各读 810 张，4,050 行、19 列，没有重复或缺票。按官方说明，三人组依次记为 C、D、E，编号 4343882785、4343883593、4343883996。对照 A、B 为 4343880271、4343882583。逐人表 Abnormal 实际用 0、1，另 15 列及最终表用 NO、YES。异常与至少勾选一项（包括 Other）在每一行都一致。按三人多数重建 810 × 16 个最终格全部吻合。Other 本身获多数有 13 张，另有 45 张因多数判异常却没有一项具体征象获多数而补记，合计 58 张。[定义核查](../five/results/definitions.csv)
- **原文数据。** 表 1 的 810 张、532 人、年龄中位数 49.5、女性影像 375、异常 578 均复现。以三人多数作参照，[A、B 各判异常 485 和 526 张](../five/results/readers.csv)，连同判正常数、灵敏度、特异度和两个预测值，对上表 3 的两行点估计。补充表 4 的 15 个征象阳性数逐项一致。
- **版本辨别。** 补充表 7 是 16 × 16 的多标签共现表，行为三人复核，列为公开报告提取标签。一张有多项的影像会进入多个格子，不能直接把行列相加。用四征象文件中附带的 Finding Labels 重建，256 格全对。换成 Zech 训练版会差 17 格。逐片比较有 6 张旧标至少一列改变，均在这次 188 张之外。[逐格核对](../five/results/supplement.csv) · [复算程序](../five/sources.py)
- **四征象文件中的读者角色。** [官方逐读者表复算](../five/results/four_readers.csv)的 1,962 张测试片有 5,868 行、11 个读者编号。22 张各有两个编号，1,940 张各有三个编号。两张出现四行、一张出现五行，都是同片读者编号重复。408 张留出交集内，两张只有两名读者，另有一张四行但仅三名读者。无法据此建立四名独立读者的基线。不要把全征象五人表与此文件混用。四征象验证表的张数差异继续单列。

## 四征象验证表的两行差异

- **验证表仍无法定位两行差异。** 图 1B 写 2,412 张、835 人，四列阳性依次为 43、310、1,031、114。本地存档有 2,414 张，人数及这四个总数相同。若只多两行，且只要求保留人数和四项阳性数，能删的必为四列全 NO 且患者另有片的记录，共 902 张。两两组合中排除会删光同一患者两张片的 62 对，剩 902 × 901 / 2 − 62 = 406,289 对。这只是满足这些总量的删法数，不能确认差异确由多行造成。正式测试完全分开。

## 身份和时间怎样核查

- 2018 年 4 月 30 日提交的 `cxr_dataset.py` 读取 `nih_labels.csv`，按 fold 分组。训练代码分别取 train 和 val，评估从 test 读取，写出每张的 Image Index 和分数。程序只作文本核对。对全部测试片按 Image Index 连接旧表和分数，逐项核对阳性行数、并列折半的 AUC 与发布表 `retrained auc` 列。AUC 不是用后来读片意见计算的。
- 独立于 Git 提交日期，再沿 Software Heritage 的[访问](https://archive.softwareheritage.org/api/1/origin/https://github.com/jrzech/reproduce-chexnet/visit/1/) → [快照](https://archive.softwareheritage.org/api/1/snapshot/0169316ae66f5b3fab313432738c52ade9436cf0/) → [提交](https://archive.softwareheritage.org/api/1/revision/79ffc2b66da12836902ea7b3f216dd96275d4148/) → [根目录](https://archive.softwareheritage.org/api/1/directory/056c362c2e348e527790541395ef5ab442f4068b/) → [分数目录](https://archive.softwareheritage.org/api/1/directory/f1ac8f6b8e8d7d43df3dcf5e562feac281d99701/)核对七个文件。README 修改过，未计入七个。只能说明在专家研究发表之前分数已有存档，不能证明无人提前见过任何复核结果。
- 四征象最终复核表按 Image Index 连接，Patient ID、Follow-up #、Patient Gender 和 View Position 必须逐项相符。两个复核组同时检查影像和患者互斥。专家列只许 YES 或 NO，空值会中止复算。原始 Finding Labels 单独核查版本变动，不用它替换当时训练用的列。
- [RSNA 映射](https://s3.amazonaws.com/east1.public.rsna.org/AI/2018/pneumonia-challenge-dataset-mappings_2018.json)内的 img_id、StudyInstanceUID、SOPInstanceUID 各有 30,000 个不同值。[标注文件](https://s3.amazonaws.com/east1.public.rsna.org/AI/2018/pneumonia-challenge-annotations-adjudicated-kaggle_2018.json)内含 Team 1、Team 2、Team 2a、Calculated 和 Adjudication 等组。按检查编号连接，有实例编号时再交叉比对。尽管文件名含 adjudicated，本次只用 **Team 1** 五类人工记录，检查一张片只有一名有效读者，创建年份为 2018 年且无机器标注 ID。多个框取最高概率级别，正常和异常但无阴影单列。Calculated 的可用张数另记，未将其当作另一次独立判读。未直接核实跨资料读者身份、实际采样时间或两次复读先后。

## 复核和数据表

在仓库根目录运行，只需要 Python 3.10 以上标准库。

~~~powershell
python -B -X utf8 propositions/H034-independent-review/analyze.py --check
python -B -X utf8 -m unittest discover -s tests -p test_h034_independent_review.py
python -B -X utf8 propositions/H034-independent-review/analyze.py --check --verify-local
~~~

第一条在无原件时核查[来源清单](sources.csv)格式及七张数值表间的计数与算术一致性。第二条含穷举小样本、跨界同分、重复编号和隔离复核测试集的检查。第三条按清单的 file 列从 `data/raw/tier1_fulltext` 读取本地快照，校验长度、SHA-256、存档关系后从头复算。动态页面和 API 会随时间更新。只有同时使用 `--verify-local` 且省略 `--check` 时才重写汇总。

| 输出 | 内容 |
| --- | --- |
| [splits](../results/splits.csv)、[auc](../results/auc.csv) | 原复现版的影像、患者、分数覆盖和历史标签 AUC |
| [overlap](../results/overlap.csv)、[margins](../results/margins.csv) | 每组进入早期训练、调参及测试的数量，专家和旧标分别有无、版本分歧 |
| [readers](../results/readers.csv) | 同一张片能找到的其他人工观察，五类之和等于有效片数 |
| [pilot](../results/pilot.csv) | 仅验证部分。old 为早期标有与否，top 和 rest 分别为入选和未入选。人数跨组可能重复。名额为零时入选列和期望留空 |
| [deletions](../results/deletions.csv) | 旧表未标结节或肿块组按严格分数排序，假定多出零至两行时的精确范围。删 d 项、留 k 个名额，只须穷举原前 k+d 中删哪些，其后的删除等价 |

另见[留出检验复算命令](../heldout/README.md#复算)。[分层表](../heldout/results/strata.csv)的 old 为 Zech 版旧标，hits 为入选的分歧，missed 为未入选的分歧，introduced 为一律反转才引入的分歧。gap 为入选组分歧率减去其余组分歧率。p_upper 和 p_holm 只用于每人一张。另有三张表分别记录[两种假设改法](../heldout/results/actions.csv)、[逐人剔除](../heldout/results/drop_patient.csv)和[事后改计界限](../heldout/results/recoding.csv)。[五人读片覆盖范围](../heldout/results/reader_scope.csv)是仅按已知条件推算的范围。实际编号、标注和选片见[五人复读的复算命令](../five/README.md#复算)。
