# H030 数据与复算

[报告](../README.md) · [论文和补充材料](../evidence.md) · [方案及追加项](../protocol.md) · [61 份本地原件清单](sources.csv)

## 来源与版本

核查日 2026-12-28。原件路径相对 data/raw/tier1_fulltext/，不将论文、原始序列或整份图谱加入版本库。清单记录保存的内容、URL、字节数和 SHA-256。动态网页和检索接口重取后可能变化。H030 复用 [H029](../../H029-kinome-negatives/data/README.md) 的初始对齐和部分原件，脚本不会自动请求网络。引用 Google DeepMind 与 EMBL-EBI 的 AFDB 原始发行 afk_1，参考 UniProt 2025_03，图谱及派生注释遵循 [CC BY-NC 4.0](https://ftp.ebi.ac.uk/pub/databases/alphafold/annotations/AlphaFold_Kinome/LICENSE.md)。重新分组、计数和原文判读由本项目完成。

| 输入 | 用途与口径 |
| --- | --- |
| [H029 增录](../../H029-kinome-negatives/data/changes.csv)、[审核](../../H029-kinome-negatives/data/review.csv)、[名次](../../H029-kinome-negatives/data/rank_inputs.csv) | A178、A117、A161 是 H029 本地索引。以 SIGNOR 子组 direct 三条为目标。大组限跨家族增录中可按原位置评分的 78 条。 |
| [参考序列](reference.csv)、[位置](sites.csv)、[论文坐标检查](positions.csv) | 三底物、八种酶各自重新计算 UniProt 人类主序列 MD5，与 AFDB 下载件比对。三处用一基坐标定位 S。保留序列版本及最近序列更新时间。未假设论文中的片段、构建体和参考序列相同。 |
| [AFDB 计数](counts.csv) | 从 211,888 行中读取全部 78,822,336 个分数。三处各 372 行，用下载表精度，不采用 API 两位小数。原始下载分数的同分区间与两位小数的区间见 [pairs](../results/pairs.csv) 和 [sites](../results/sites.csv)。 |
| [全样本分位重排](scaled.csv) | 70 个可评分位置上所有 143 条旧配对和 78 条跨家族增录，经全图谱同残基分位重排的结果。保留原名次和重排的并列首、末。70 个位置中 55 处为 S，15 处为 T。另有 8 条增录的 8 处位置缺分数，均未平移或填零。 |
| [七版存档](archives.csv)、[SIGNOR](signor.csv)、[GPS 6.0](gps.csv) | 前六版以服务区间起始日标识，末版按抓取时目录日期。只计人类且 isoforms 字段为 1 的 S 位点。SIGNOR 对应到关系编号、同一引文及参考序列局部。GPS S5 保留同位置所有物种字段。 |
| [图 6E 数值](fig6e.csv)、[质谱表](proteomics.csv) | 前者直接转录自印刷图，另查原图。后者读取原作者 Data S1 工作表 1，包括隐藏的分组明细。只保留 C 列明确为 Q13148 且唯一定位、覆盖第 92 位的行。只有第 87 行标为 S92 磷酸化。两类数据均未重新测定。 |
| [检索](searches.csv) | 三个 Europe PMC 关键词组合的命中与各自引文接口返回，含原论文、评论、综述等。其他定向检索和原件在清单。文字判读见 [evidence](../evidence.md)，没有第二位独立审阅者。 |

## 两个方向的排序

对每个酶和每个目标位点，令 L、E、H 为参照中分数低于、等于、高于该分数的位置数，N = L + E + H。目标自身计入。按分数从高到低，目标位置在同酶中的并列名次区间为 [H + 1, H + E]。百分位为 100 × (L + E/2) / N。分位越高，表示同一种酶给这个位置的分数越靠前。

再固定位置，在 372 个酶之间按各自百分位排序。各酶的参照分母相同，代码直接比较整数 2L + E，避免小数舍入造成假并列。并列一律用最末名次判断前十。每种酶平时进入前十的次数等于其得分严格高于各位点第 11 高分的次数。若并列跨过第十名，计入的酶可以少于 10 种。

- all 为全部 211,888 个人类位置，S 为其中 153,611 个丝氨酸位置。另有 58,277 个苏氨酸位置。大组重排对后者使用单独的 T 参照。每个位置等权。
- S_band 为 S 位置且 AFDB 置信档相同，三个目标的参照数依次为 39,829、17,875、39,829。档位使用模型自身输出，属于事后敏感性检查。
- protein 为同一底物全部位置，含 S 与 T。仅 27、36、10 个位置，大量并列，需读[并列范围](../results/backgrounds.csv)。位点内的 ETD@10 复核允许原表单项及总数六位小数各有半个末位舍入误差。

按酶重新缩放会一并消去部分真实的酶谱广度、校准差异和研究覆盖差异，不能声称已分离三者。没有将各列当成独立样本进行显著性检验。

## 同一位点的两类命中

[history](../results/history.csv)按底物号、残基和位置合并。旧酶去重，增录只纳入 H029 的跨家族关系。这里的两类合并不等同新版完整标签。3 个位置在新版没有完整保留旧关系，另给出其余 67 个位置的统计。

[coverage](../results/coverage.csv)以位点为分母，按各组最高分配对的名次划分四类。另按每条配对独立计数，避免指标混淆。one_each 要求恰一条旧记录和一条跨家族增录，34 个均保留原记录。去掉三个主例后该组少一处，另外两例本来就各有两条旧关系。other_sites 剔除三例，与 retained 都剩 67 个，但成员不同。

[omission](../results/omission.csv)从 34 个位置逐一去掉共享任一端酶或共享底物的位置。差距为 100 × (旧命中数 − 新命中数) / 剩余位置数。[rescaling](../results/rescaling.csv)的 raw_rank 用原名次，scaled_last 用上述分位最末名次。gps6_human_site 只看 H029 gps6_names 是否非空。分层不代表训练集和测试集。全部统计均为回顾性描述。

## 在项目根目录运行

```powershell
python -B -X utf8 propositions/H030-kinome-cases/analyze.py --check
python -B -X utf8 -m unittest discover -s tests -p test_kinome_cases.py
python -B -X utf8 propositions/H029-kinome-negatives/extract.py --check
python -B -X utf8 propositions/H030-kinome-cases/extract.py --check
python -B -X utf8 propositions/H030-kinome-cases/figure.py
```

前两行用标准库和小表，复算 8 张结果表并检查跨表一致性。第三行可选，核验 H029 来源。第四行需要本地原件、Python 3.11 及以上和 NumPy，校验 61 份缓存并重建 10 张机器提取表。图 6E 的人工转录、文字判断和图像目视检查不由脚本替代。去掉 --check 会重写对应表。最后一行可选，需 Pillow 和中文字体，可用 H030_FONT、H030_BOLD 指定。
