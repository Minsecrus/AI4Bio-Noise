# H032 数据与复现

2026-12-29。上游为 [H027](../../H027-rare-states/data/README.md) 及 [H028](../../H028-conditions/data/README.md)。[计划](../protocol.md)写在取得新分数前，追加重分配和轴序对照均在看过结果后。材料只用于探索性分析。

1. [context.csv](context.csv) 的键为 UniProt、PDB。样本固定为 H028 主组的所有历史和受评后期记录。用 RCSB Data API 的 [GraphQL 查询](../archive32.py)分 20 批读取聚合物、作者和条目标识。[sources.csv](sources.csv) 登记请求与返回 SHA-256。每个文件保存在本机被忽略的 `data/raw/tier1_fulltext/H032/meta/`，联网取回只补缺。KLIFS 配体取 H027 留存的分表，逐份核哈希并按 structure_ID、PDB 和作者链名核对。
2. partners 是除目标外的 UniProt 标识集合。没有可映射标识的其他实体按聚合物类型标出，不能推断身份。目标自身多链不增加伙伴。phosphorylation 为目标作者链所在实体中 SEP、TPO、PTR 的种类和次数，多链不一致留空。none 表示档案没有相应标记，无法证明样品中不存在。ligands 合并档案中选中链的主位与变构配体标识，零值不计，集合完全相等且非空才匹配。三类均为事后归档信息，不能将结合状态直接带入测前预测。
3. authors 是主论文及提交者姓名做 NFKD 规范、小写折叠、仅保留字母与数字后在这批材料的顺序编号。按同篇论文取并集。异名、同名和跨机构合著都有限制。目标是同蛋白内比较，剔除时整篇去除并重新计算论文票重。固定剔除使用全部检验记录的元数据，属于回顾性压力测试。目标类别不参加拟合。未核实的采集日不等于公开日，见[日期审计](../dates/README.md)。
4. vote 用 H028 匹配规则，ridge 用相同档案字段，生长条件改为三项完全相同。标签矩阵 Y、论文票重 W、历史频率 p。对核矩阵 K，求解 (K + W⁻¹) α = Y − p，输出 p + K* α，负值截零后归一化。无任何匹配的离散项对该目标核值为零。晶格核只用于回归，公式见计划。每种方法内部比较新增字段。两种方法对连续字段的编码有别，差额不能全归因于模型。
5. [summary.csv](../results/summary.csv) 中 p、m、l、x 分别对应伙伴、磷酸化、配体、晶格，matched 是至少匹配一条历史记录的目标数，前两项包括 none。predictions 同名列为匹配的历史记录条数。micro 单条等权。within 是把该蛋白全部预测替换为其均值后的误差减原误差。positive 只去掉伙伴或磷酸化的 none 匹配。omit_largest 使用 H028 已确定的五蛋白组，重新平均。control 把同蛋白内各供体按评分权重独立重配的损失取期望，枚举中包括目标自身，构建体、生长条件和原目标标签保持不动。
6. [补查的 18 号空间群](axis18.csv) 来自 RCSB 的 symmetry 字段。只将 P 2 21 21 的轴循环为 b、c、a，对应角度也循环，再重算剔除与预测。[敏感性程序](../sensitivity.py)保存原接口调用。没有对所有等价晶胞做普遍化处理。

在仓库根目录执行，主分析使用 Python 3.10+ 和 NumPy。第一次只需已提交的小表。若有原件，可在下列两条命令后各加 `--verify-local`。刷新缺失的原件时先用 `archive32.py --fetch --check`，再用 `sensitivity.py --fetch --check`，需同时具备 H027 的 KLIFS 缓存。上游资料若变化，保留差异另查。

~~~powershell
python -B -X utf8 propositions/H032-sample-context/analyze.py --check
python -B -X utf8 propositions/H032-sample-context/sensitivity.py --check
python -B -X utf8 propositions/H032-sample-context/plot.py
~~~

图另需 Matplotlib 和项目字体。子研究各有独立的来源表与复查入口，见 [CDK2](../cdk2/README.md)、[BTK](../btk/README.md)、[观测文件](../observations/README.md)和[日期](../dates/README.md)。
