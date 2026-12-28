# H028 · 数据来源与复算

2026 年 12 月 28 日取得的探索性材料。原始响应留在被 Git 忽略的 `data/raw/tier1_fulltext/H028/` 中。未更改正式文献池、人工核验标记或 H027 的原表。所有论文数字、图形读数和项目统计分开列出。

## 公开输入

1. 蛋白、代表链、首次公开日、主论文及四态分类沿用 [H027 的 records.csv](../../H027-rare-states/data/records.csv) 和[选取规则](../../H027-rare-states/data/README.md)。联合键为 UniProt 和 PDB，不能单按 PDB 拼接。共 3,285 个唯一组合，3,282 个不同 PDB。原表固定了样本纳入和结果。H028 未使用其中 AlphaFold DB 单一预测的类别当输入。选取范围仍受该预测可用性限制。
2. [来源清单](sources.csv)登记 27 次 [RCSB Data API](https://data.rcsb.org/) GraphQL 响应，另有 8 份论文、图、项目页和技术文章。请求参数和字段在 [archive28.py](../archive28.py)。按升序每批至多 125 个 PDB 编号。清单保留请求编号、URL、原始字节数及 SHA-256。文件按收到的字节保存，部分网页为 gzip 编码。在线库、网页和 JSON 顺序可能改变，同一查询未必返回相同字节。
3. [conditions.csv](conditions.csv) 每行对应 H027 一条记录。按作者链号在条目中找唯一聚合物实体，对规范序列去空白、转大写后取 SHA-256，只保留摘要。同条记录多链要一致，出现歧义或非常规字母不作匹配。序列相同不保证化学修饰、配体、缓冲体系或样品历史相同。没有逐行公开蛋白序列。
4. 生长条件取单条 `exptl_crystal_grow` 记录的 pH、温度（K）与方式。方式转大写并规整空白。3LW0 和 5FGK 的 pH 登记为零，原表如实保留，匹配时当作不确定。完整三项共 2,112 条。另有 3,242 条可比构建体，3,285 条晶格记录。空间群取国际表编号，晶胞按存档轴序取三条边长（Å）和三个夹角（度），未搜索等价晶胞。[计划](../protocol.md)给出全部阈值。没有把缺失与缺失视为匹配。
5. [MET 旁证](met_audit.csv)是看到条件重复后从 H027 的 KLIFS `klifs_12.json` 复核的两行。对应 [7Y4U](https://www.rcsb.org/structure/7Y4U) 和 [9IVB](https://www.rcsb.org/structure/9IVB)。仅作事后证据，未提供给模型。

## Google 资料和图形

原始资料的逐篇页码、版本和链接见[专题核查](../deepmind.md)。两篇 Co-Scientist 文件为同一成果不同版本。以下表均为已发表汇总或图形读数。

- [negative_counts.csv](negative_counts.csv) 和 [kinome.csv](kinome.csv) 人工转录 Basu 等论文第 13 页附图 1b–d。保留位点数、配对数和检验指标名称。复算只做加减、比例、分母核对。未取得逐项决策或三次推断的逐位置排名。
- [kinome_fig2c.csv](kinome_fig2c.csv) 从第 5 页图 2c 提取刻度、圆心与横线两端的 PDF 点坐标。对每行用 `22.5 × (x − x零刻度)/(x正7.5 − x负15)` 换成相对变化百分数。[图形重算](../results/kinome_ablations.csv)显示两项最大损失与第 4 页正文的约 15% 和 11% 一致。仅给定版本适用，使用误差条原端点。
- [casp_pixels.csv](casp_pixels.csv) 记录 Google [原图](https://antigravity.google/assets/image/blog/casp17-msa/figure-1-tm-scores.png)各柱的横坐标和顶部首个红通道小于 225 的像素行。图为 2,048 × 701，图像原点在左上角。横轴零线取 y = 578.9，每个单位 422.4 像素。按像素中心换算 `(578.9 − y − 0.5) / 422.4`。目标编号和案例序号按原文登记。H2424 灰色虚框为未提交，留空。成对均差直接由柱高差求得，任一柱顶偏差不超过 1 像素时，均差最多受影响 2/422.4。这个范围不包含正文与制图数据差异。
- [deepmind.py](../deepmind.py) 计算并核对图形。置信区间来自作者图，不是对未提供的原始预测重新进行统计推断。CSV 保留计算小数用于校验，报告按读图精度取舍。

## 复算入口

在项目根目录运行。离线分析只需 Python 标准库。若查看本地原件的矢量坐标和图像像素，另需 PyMuPDF、Pillow。绘图另需 Matplotlib 和项目[图形脚本](../../H016-audit-budget/plot.py)所列字体。

```powershell
python -B -X utf8 propositions/H028-conditions/analyze.py --check
python -B -X utf8 -m unittest discover -s tests -p test_conditions.py -v
python -B -X utf8 propositions/H028-conditions/plot.py
```

原件缓存齐全时运行以下命令。后一项另需 H027 的 KLIFS 原件。

```powershell
python -B -X utf8 propositions/H028-conditions/archive28.py --check
python -B -X utf8 propositions/H028-conditions/analyze.py --check --verify-local
```

缺少原件时，可用 `python -B -X utf8 propositions/H028-conditions/archive28.py --fetch --check` 只取缺失原件并核对现有输入表。动态网页和数据库可能已经更新，校验不符时先比较版本。省去 `--check` 将重写本单项的派生表。不会重写上游的 H027 数据。

## 怎样复核统计

[analyze.py](../analyze.py) 按首次公开年份分期，跨蛋白排除历史已出现的主论文。论文按 H027 整理的 DOI 或 PMID 标识，仍可能有一文多标识。主组内，每行评分权重等于 1 除以蛋白数、该蛋白后期论文数和该蛋白在该篇论文的条目数。模型列名后的 cidi、cido、codi、codo 为四类概率。指标用未取整值计算。

- [coverage](../results/coverage.csv) 给出各步分母。[predictions](../results/predictions.csv) 的 S、G、L mass 为历史匹配行的论文权重和。[scores](../results/scores.csv) 给出九种比较下的全部评分。[proteins](../results/proteins.csv) 中的 cluster 为共享任一历史或后期论文所形成连通组的最小蛋白编号。重采样按连通组抽取后仍按各自权重平均，固定已拟合的历史分布。随机种子 2801。
- 若 p 是每条预测，u 是本蛋白预测的加权均值，Y 是状态指示向量，记 B(p) 为加权平均平方距离。在 [gains](../results/gains.csv) 中，shift 等于 B(u旧) − B(u新)，within 是 B(u) − B(p) 的新旧之差。两者相加恰等于总降幅。独立重配预测与状态的精确期望为 B(u) 加上 p 到 u 的平均平方距离，见 scores 的 shuffled 列。独立重配保留边际权重，允许抽到原条目。
- [diagnostics.py](../diagnostics.py) 只做事后比较。[weights](../results/weights.csv) 的 size 按蛋白的后期条目数加权，entry 在蛋白内按条目等权。[transitions](../results/transitions.csv) 给出首选由错到对等四格数。按同蛋白、异论文、异状态组成的配对见 [cross_paper](../results/cross_paper.csv)。两条预测交换后平方项相抵，只需比较两种状态的概率差。[subgroup](../results/subgroup.csv) 列出删组前后两种对照。共享文献关系由全体入组蛋白确定。
- [same_conditions](../results/same_conditions.csv) 在全部时期按记录值完全相同分组，只列跨至少两篇论文的组。它与用于预测的容差匹配具有不同分母。
