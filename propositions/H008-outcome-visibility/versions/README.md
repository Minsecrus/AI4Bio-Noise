# 六项试验的早期登记与原始主要结局

2026 年 12 月 29 日 · [H008](../README.md) 公开档案回查 · [逐项登记](versions.csv) · [原件清单](sources.csv)

**六项试验都查到早期登记页，四项还能核到登记表的原始主要结局栏。** 另两项只找到修订过的早期页，不能确定最初登记内容。这里核查的是结局和时间点，疗效是否达标仍需独立的成功标准、实际结果和可比终点。

| 试验与归档证据 | 最初提交日或早期页末次更新日 | 对应的主要结局 |
| --- | --- | --- |
| [NCT03194217 原始栏](https://web.archive.org/web/20210525175251/https://www.clinicaltrials.gov/ct2/show/record/NCT03194217) | 2017-06-20 提交 | ESS 嗜睡量表从基线至第 6 周的平均绝对变化 |
| [NCT04251910 原始栏](https://web.archive.org/web/20210523084817/https://www.clinicaltrials.gov/ct2/show/record/NCT04251910) | 2020-01-30 提交 | 7 天内不良事件、实验室检查异常、生命体征异常、心电图异常四项发生率。24 小时 PAS 镇静效果列为次要 |
| [NCT03861143 早期页](https://web.archive.org/web/20191214174151/https://clinicaltrials.gov/ct2/show/NCT03861143) | 2019-11-11 更新 | 第 12 周临床缓解率，Mayo 总分 ≤2 且各分项 ≤1 |
| [NCT03870334 原始栏](https://web.archive.org/web/20210507110138/https://www.clinicaltrials.gov/ct2/show/record/NCT03870334) | 2019-03-08 提交 | 第 12 周临床缓解率（CDAI <150）与内镜应答（SES-CD 较基线下降 50%） |
| [NCT03449446 早期页](https://web.archive.org/web/20181105185611/https://clinicaltrials.gov/ct2/show/NCT03449446) | 2018-10-26 更新 | 最长 52 周不良事件和实验室异常比例，第 48 周纤维化改善至少一级且 NASH 无恶化者比例 |
| [NCT04999839 原始栏](https://web.archive.org/web/20211203111451/https://clinicaltrials.gov/ct2/show/record/NCT04999839) | 2021-08-02 提交 | 第 12 周达到 PASI-75 的受试者比例 |

## 同一试验的主次标识发生过变化

[NCT03870334 的早期页](https://web.archive.org/web/20191215110653/https://clinicaltrials.gov/ct2/show/NCT03870334)列有两个主要结局。[2021 年 5 月 7 日存档的登记表](https://web.archive.org/web/20210507110138/https://www.clinicaltrials.gov/ct2/show/record/NCT03870334)并列原始栏和当时的现行栏。2019 年 3 月 8 日提交的原始栏有两个，2021 年 3 月 10 日提交的现行栏只剩临床缓解一项。原始与后续的次要栏都已有内镜应答。可确认内镜应答不再列为主要结局，不能据此断定后来才新增次要结局、推断选择动机或断言结果消失。两个日期不一定是首次改变该字段的确切时间。

## 补查 NCT03861143 的版本列表

另查 Internet Archive 的 CDX 索引，取得 [2021 年 5 月 21 日归档的历史页](https://web.archive.org/web/20210521105056/https://clinicaltrials.gov/ct2/history/NCT03861143?V_4=View)。该页同时列出[前十版的变更类别](history_v4.csv)和第 4 版正文。第 1 版于 2019 年 2 月 28 日提交，第 2–7 版均未标注结局变更。第 4 版于 2020 年 1 月 3 日提交，唯一主要结局与上述早期页一致。若变更类别完整，可以间接追溯至第 1 版。由于尚未取得第 1 版全文或原始栏，主表继续保留早期页标记。

第 8 版于 2020 年 12 月 10 日提交，首次标记结局变更。该列表未区分主要、次要或其他结局，不能直接将此日期视为主要结局改变之日。[独立原件指纹](source_v4.csv)与[核查程序](v4.py)另列，不计入下面 22 份原始查询及页面。

## 核对办法

使用 Internet Archive 的公开可用性接口查询旧站详情页及表格页，统一取距 2017 年 1 月 1 日最近的可得快照。日期早于六项试验各自的首次公布日。选择规则只能说明该接口在查询时返回什么。表格页原始主要结局栏明确列出初始内容的有两项，另两项标为与该快照的现行项相同，且后两项的早期详情页末次更新日与首次公布日相同。没有表格页的两项在程序中标为 `early_only`。没有获得逐版完整记录。

[脚本](audit.py)核对 12 个查询响应和 10 个旧网页的文件指纹，按注册号、日期、主要结局文字锚点和观察窗复核中文表的依据。表中用语是人工可读的概括，未作独立双人抽取。原件在本机忽略目录 `data/raw/tier1_fulltext/H008/versions/`。需 Python 及 lxml。缺原件可在命令后加 `--fetch` 仅补缺失文件。网页重放标记和返回的快照可能变化，字节不符应回查原件。

~~~powershell
python -B -X utf8 propositions/H008-outcome-visibility/versions/audit.py --check
python -B -X utf8 propositions/H008-outcome-visibility/versions/v4.py --check
~~~
