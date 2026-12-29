# 公开记录能否恢复 M6APred-EL 的逐行身份？

2026-12-29 · [H026 行序审计](../data/README.md) · [来源及校验值](sources.csv) · [原库 22 张 CSV](tables.csv) · [同账户跨库相同文件](matches.csv)

**查到了分折前打乱行序的另一份程序，仍缺把 PSNP 分数逐行连回原编号的记录。** 这条线索可以检验集成投票的不同输入是否按同一顺序排列。第三、四问中关于旧负例的判断仍须注明 PSNP 行序假设。以下为公开档案和文件结构核查，没有运行作者模型。

**续查有三项进展。** [同账户另一份 PSNP 运行输出](psnp/README.md)与公开预测表的十折计数、汇总和 AUC 全部相符，限制整折调换后只剩原序。[均分反推和原刊曲线](../ordering/recovery/README.md)可以追到每行的三项分数。[另两库的版本与分叉](versions/README.md)还找回两项总数相同的历史输出，以及一个指向其他工具的综述网址。这些资料仍缺当次输入编号。

## 同一账户留下两种分折顺序

- [2017-12-14 提交的 GAC_RFH_cross_validation.ipynb](https://github.com/chr2117216003/machine_learning/blob/45e16ca9397ee2f44351f89ce9b1b3e42920c602/before_december_code/GAC_RFH_cross_validation.ipynb) 首个代码单元读取 `GAC_RFH.csv`，分别取第 1–1,307 行和第 1,308–2,614 行。两次调用 `sklearn.utils.shuffle`，**每次都传入整数 0**，然后按 `KFold(n_splits=10, shuffle=False)` 同步切分两类。只看最后一个参数会漏掉这一步。程序写出的名字为 `GAC_RFH_independent_predict.csv`，发布表名为 `GAC_RFH_independent_test__.csv`。前者是可检验的候选顺序，缺少连接两份文件的运行记录。
- [同库 before_december_code](https://github.com/chr2117216003/machine_learning/tree/c9ef27457479ddf77b73bf5529f851cdd610e4e2/before_december_code) 的 `PSNP_select_num.ipynb` 与实验目录的 `PSNP.ipynb` 具有相同 Git 文件对象标识。其余四个笔记本和基准输入也逐个相同。两处保留的是同一份内容，不能据此给分数表增加独立的身份佐证。`PSTNP.ipynb` 中另有分两类打乱的写法，输出语句被注释，不能据此推定发布版 PSNP 或 PSTNP 用过该顺序。
- `fetch_PCP_feature.ipynb` 写入 `PCP_2.csv`，`PCP.ipynb` 读取 `PCP.csv`，输出名为 `PCP_independent_predict.csv`。后者和 [december_code](https://github.com/chr2117216003/machine_learning/tree/c9ef27457479ddf77b73bf5529f851cdd610e4e2/december_code) 中的 PCP 及两个副本都在注释里提到打乱，但分折处均为 `shuffle=False`，未见实际调用 `shuffle()`。没有从这些文件确认发布版 `PCP_predict.csv` 的行序。

## 正例编码也需要区分

[论文](https://doi.org/10.1016/j.omtn.2018.07.004) 的 *Prediction Framework of the Proposed Predictor* 段将预测值 0 解释为阳性。[公开 PSNP 笔记本](https://github.com/chr2117216003/M6APred-EL/blob/e28ab43983a57df921a039961fe7ebe43f58064b/code_used_for_experiments/PSNP.ipynb) 先拼入正例，给测试集前半段赋 1，在 `performance` 中把真实值和预测值同为 1 计作 TP。[投票笔记本](https://github.com/chr2117216003/M6APred-EL/blob/e28ab43983a57df921a039961fe7ebe43f58064b/code_used_for_experiments/vote_ALL.ipynb) 也将第一列为 1 的行归入正例。按文件中的 **1 为阳性**，PSNP 的灵敏度和特异度分别复现表 2 的 74.89% 和 73.67%，同时对调两列的正负含义会互换这两个值。该核对能确定复算采用的编码，无法确定线上界面是否另行转换或任何一行的原始身份。

## 哪些渠道可能保存了逐项分数

| 核查对象 | 本次能确认的范围 |
| --- | --- |
| [M6APred-EL 原仓库](https://github.com/chr2117216003/M6APred-EL/tree/e28ab43983a57df921a039961fe7ebe43f58064b) | 唯一公开分支 master 可达 6 次提交。除 README 外的 43 个文件均于 2017-11-28 同一次加入，后来只改过 README。公开分叉、标签、发布、议题和提交评论列表均为空。 |
| [实验目录](https://github.com/chr2117216003/M6APred-EL/tree/e28ab43983a57df921a039961fe7ebe43f58064b/code_used_for_experiments) | 15 张 CSV 均为 2,614 行、3 列，没有编号列。按相邻行第一列切换次数，7 张切换 19 次，其余 8 张仅 1 次。第一列能检验类别块排列，不能辨别同类内顺序。 |
| [服务器目录](https://github.com/chr2117216003/M6APred-EL/tree/e28ab43983a57df921a039961fe7ebe43f58064b/source_code_used_for_webserver) | 同名 `PSNP.csv` 有 51 列，是特征表。`PSNP_predict.csv` 有 3 列，第一列只切换 1 次。对应读取程序载入一个已保存的模型，按输入前后半段生成第一列。没有给出各折留出行号。 |
| [2018-09-20 作者站快照](https://web.archive.org/web/20180920150621id_/http://server.malab.cn:80/M6APred-EL/) | Download 栏列出基准输入、PCP 和 RFHC-GAC 两张特征表及 PSKNP 程序，并说明拆成十折后才提取 PSKNP 特征。没有列逐项留出表。Wayback 对这四个下载地址均未返回可用快照，无法核实代码是否和 GitHub 相同。 |
| [原文](https://doi.org/10.1016/j.omtn.2018.07.004)与更正 | [原刊 XML](../data/sources.csv) 中未见补件或关联更正节点，Europe PMC 的附件标记为 N，标题检索仅返回原文，Crossref 的 relation 为空。这些检查不覆盖无关联标记的勘误。 |
| 其他公开资料 | GitHub 仓库名及 README 含分叉检索均只返回原库。该账户 36 个公开仓库中，检查 14 个非分叉仓库的默认分支文件树。另在 DataCite、Zenodo 查询完整模型名，在 Figshare 查原文 DOI，均返回零项。没有覆盖私人归档或未索引副本。 |

## 网站目录能独立确认行序吗？

[按类内文件次序核对](web_order.csv)发现，实验 PSNP 分数与网站目录的 PSNP 输出在正负类分别相关 0.968 和 0.964。其余两张投票分表与各自的网站输出均在 −0.04 到 0.05 之间。两份文件名含 `idepe_self` 的参照与同方法网站表的相关均超过 0.9999。两者可能共享生成过程，不能重复计为两份独立证据。结合[候选回排](../ordering/README.md)，PSNP 与其余两张发布表不能默认共享行序。

[网站目录](https://github.com/chr2117216003/M6APred-EL/tree/e28ab43983a57df921a039961fe7ebe43f58064b/source_code_used_for_webserver)中的 `m6a_data.txt` 和实验版的文件对象相同。但程序实际读的是未随库保留的 `in.txt`，没有证据说明当次输入就是该文件的原顺序。网站分数也没有折号。高相关支持两表的相对对应，不能证明每一行对应到哪个历史位置。

## 如何核对

从 [来源表](sources.csv) 的 URL 读取响应，将文件保存在本地忽略目录 `data/raw/tier1_fulltext/H026/lineage/`，按原始字节比较 SHA-256。动态接口会变化。原库及两个相关仓库的版本分别为 `e28ab439`、`c9ef2745` 和 [`57bafc6d`](https://github.com/chr2117216003/Bioinfomatics/tree/57bafc6d71c21c0df710f873e41badc1b1aa5f70)。按递归文件树的 blob 标识做相等连接即可核对 [11 对相同文件](matches.csv)。对后两库默认分支的 105 和 33 份 Python 文件、笔记本代码单元检索打乱与重排语句，排除路径含 `checkpoint` 或 `thaliana` 的文件。来源表逐项列出关键代码，其他文件可按相应目录树查回。

对原仓库运行 `git log --all --name-status` 可查变更范围。按 [表清单](tables.csv) 的相对路径读取该版本原始文件，按无表头 CSV 计数。仅对三列表统计第一列相邻值变化的次数。没有解包模型对象，也未用后续观测挑选顺序。能直接消除行序歧义的材料仍是带原编号和折号的当次留出表，或能逐行连到这张分数表的当次索引记录。


运行 `python -B -X utf8 propositions/H026-training-labels/lineage/verify.py --check` 可核对 51 份响应、11 个文件对应和 22 张原库 CSV，并复算网站分数相关。程序只读本地存档。原仓库的 Git 对象保存在上述目录下的 `archive.git`，固定读取提交 `e28ab43983a57df921a039961fe7ebe43f58064b` 的文件内容。未运行笔记本或反序列化模型。
