# H011 取数说明

[研究解释](../README.md) · [计算脚本](../analyze.py) · [生成表](../results/comparisons.md)

2026 年 12 月 26 日通过 Europe PMC 定向检索，先查样本错配、组学配对及 eQTL，再查医学影像标签处理。检索词涵盖 sample mix-ups、mislabeled samples、MODMatcher、MixupMapper、removing mislabeled、label correction 等。优先保留有原始分母、具体比较组或可复核标签的真实数据。属于目的性选例，没有构造系统综述的检索分母。下列命题资料与两层正式文献池分开，未完成人工逐项签核。

| 文件 | 公开出处及定位 | 字段 |
| --- | --- | --- |
| [luad.csv](luad.csv) | [Yoo 等，2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8134945/)，Real-case datasets with mislabeling samples、图 4A、图 5A–E 及相邻结果 | 质量控制前肺腺癌队列、互换对数、跨性别对数、蛋白数、性别分组前后显著数、免疫分组共同和新增及处理后总数。取 FDR < 5%。没有从柱高猜测处理前免疫分组的精确计数 |
| [retina.csv](retina.csv) | [Lin 等](https://pmc.ncbi.nlm.nih.gov/articles/PMC11701072/)，Methods 中外部数据的处理、[补充材料](https://pmc-oa-opendata.s3.amazonaws.com/PMC11701072.1/41746_2024_1424_MOESM1_ESM.docx)表 1、2 及正文引用补图 5 的段落 | n 为有共识的影像数，按补表 1 的原顺序抄入二乘二表，行是原标签，列是复核标签。准确率依次为原始、Cleanlab 六轮、Docta 六轮、Fastdup 第二轮后平台期。只用公开真实标签部分，未混入正文表 1、2 的人工加噪处理。补表 3 的分类器表现另有分母，不用于推算标签数 |
| [mri.csv](mri.csv) | [Karimi 等，2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7484266/)，§5.1.1–5.1.3 和表 2 | 限同组 3D U-Net，依次为原标注、动态跳过高损失样本、迭代补标。列为 Dice 及病灶计数 F1。排除用 12 次精标扫描做两折交叉验证的行 |

## 数字的核查方式

[脚本](../analyze.py)用标准库读取汇总 CSV。报告精度为三位小数时，令公布值为 r，保留所有满足 r − 0.0005 ≤ k/n < r + 0.0005 的整数 k。假定准确率是固定全部影像上的单次比值，按最接近的千分位四舍五入。若实际是跨次平均或分母改变，应撤回整数界限。上述数据中取值不会正好落在半个千分位上。

本机可选核查目录为 `data/raw/tier1_fulltext/H011/`，原文不入库。来源为 [NCBI PMC 开放存档](https://pmc-oa-opendata.s3.amazonaws.com/)，对象名按 `PMC编号.1/PMC编号.1.xml` 和上表的补充文件名定位。脚本先比对四个文件的 SHA-256，再抽取补表、MRI 表及组学段落中的计数。该步骤检查转录和版本，不能替代人工审阅。

## 为什么保留其他研究作为线索

- [DRAMS](../../H010-rechecking-evidence/README.md)有新增和消失关联的外部信号估计，未单列同一清单的删除结果。
- [reGenotyper](https://doi.org/10.1371/journal.pone.0171324) 补图 S4 有删除前后比较。补图 S6 与 S7 的模拟错误设置不同，不能跨图当成同一份异常名单的纠正和删除实验。
- [Broman 等](https://pmc.ncbi.nlm.nih.gov/articles/PMC4592999/) 图 9 的处理前后结果同时涉及改正与剔除，不能单独识别纠正相对删除的增量。
