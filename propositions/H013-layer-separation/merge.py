"""Build data/ladders.csv from the four collection CSVs, applying the verifiers' corrections.

Inputs live in the collection folder (first positional argument): <subfield>.csv from the
extractors and <subfield>_check.csv from the independent verifiers. Patches include subsequent rechecks of primary tables; the originals are copied unchanged into data/collected/.
"""
import argparse
import csv
import io
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SUBFIELDS = ("protein", "single_cell", "preclinical", "drug")
FIELDS = ["ladder_id", "subfield", "task", "dataset", "metric", "better", "perfect", "role", "condition",
          "method", "value", "n", "n_unit", "level", "doi", "location", "access", "note"]

# (ladder_id, role, old value) -> column updates. One entry per verifier correction.
PATCHES = {
    # protein verifier: 84/85 covers one tolerance test only; all-checks pass rate is not stated,
    # and the clash test alone rejects one crystal in each set.
    ("protein-1", "ceiling", "98.8"): {
        "level": "C",
        "condition": "晶体配体通过单项容差测试（键长键角 25%、非共价 30%）的比例，全部检查的通过率原文未给",
        "note": "84/85；碰撞检查另拒 Astex 与 PoseBusters 各 1 个晶体，全检查口径至多 307/308。核对者更正：原记录误写为通过全部检查。终审降级：此行指标（单项容差通过率）与阶梯指标（RMSD≤2Å 成功率）不同，降为 C 级。"},
    ("protein-1", "ceiling", "69.5"): {
        "location": "Results 2.3.1-2.3.2（12840同质组+5638异质组；48075/88319=54.4%单体数据集）",
        "note_add": "终审：原 location 45.9% 为算术错误，48075÷88319=54.4%。"},
    # protein verifier: assessed set is 122 after the authors dropped 18 already-disclosed targets.
    ("protein-4", "reported", "0.39"): {"n": "122", "note_add": "核对者更正分母：评估集 122（108 autotaxin + 14 chymase），140 为剔除已公开靶点前的数量。0.42 为摘要值，与正文口径的关系原文未写明。"},
    ("protein-4", "ceiling", "0.73"): {"role": "reference", "n": "122", "note": "噪声重抽样模拟，122 个目标。与真实重复测量分开列示。"},
    # protein verifier: the denominators of the 92% and 87% are not stated exactly.
    ("protein-5", "reported", "92"): {"n": "", "note_add": "核对者：分母未明示，2,600 为输入系统数，AF3 实际打分 2,409。"},
    ("protein-5", "corrected", "87"): {"level": "B", "n": "", "n_unit": "聚类代表，精确分母未明", "note": "从全体换到聚类代表，样本和权重改变。"},
    # protein verifier: 0.47 is stated by the paper, but the extractor's derivation was wrong.
    ("protein-6", "ceiling", "0.47"): {"role": "reference", "level": "C", "condition": "pKi 成对差截断拟合后换算的单次测量 σ，采用正文值", "n_unit": "截断后分母未核实", "location": "Methods 误差定义及 Results Table 3 后的 ΔpKi<2.5 段", "note": "表 3 的 0.68 除以 √2 约为 0.48，与正文 0.47 略有差异。不能直接替代 CASF 的 RMSE。"},
    ("protein-6", "reported", "1.046"): {"value": "1.1280", "method": "Pafnucy（重训）", "condition": "PDBbind 原划分，五次 RMSE 的均值", "location": "Fig. 3ab 源表，V4:Z4 与 AB4", "n_unit": "测试复合物", "note": "protein-6 和 drug-1 为同一组数据。表 1 中对预测集成后评分的 1.046 不能同逐次 RMSE 的均值相减。更换训练集也改变了训练量和冗余度。"},
    ("protein-6", "corrected", "1.484"): {"value": "1.4836", "method": "Pafnucy（重训）", "condition": "CleanSplit，去除 711 个潜在泄漏与 1451 个训练冗余，五次 RMSE 的均值", "location": "Fig. 3ab 源表，V10:Z10 与 AB10", "n_unit": "测试复合物", "note": "protein-6 和 drug-1 为同一组数据。表 1 中对预测集成后评分的 1.046 不能同逐次 RMSE 的均值相减。更换训练集也改变了训练量和冗余度。"},
    # protein verifier: the leakage-free comparison uses a different test set, so level B not A.
    # audit P1-7: detection-rate ceilings in an AUROC ladder (perfect=1 not meaningful for them).
    ("protein-2", "ceiling", "16"): {"note_add": "终审：此行为检测率（%），非 AUROC，与阶梯指标不同；C 级已保证不参与差值计算。"},
    ("protein-2", "ceiling", "59"): {"note_add": "终审：此行为检测率（%），非 AUROC，与阶梯指标不同；C 级已保证不参与差值计算。"},
    ("protein-2", "corrected", "0.611"): {"level": "B", "note_add": "核对者：与报告值不在同一测试集上，降为 B 级（原 note 中 level=A 已更正）。"},
    ("protein-2", "more_data", "0.637"): {"note_add": "核对者：n=292 为严格语料计数；原文自己提出可能存在数据污染，非干净的覆盖增益。"},
    # drug verifier: 13,732 pairwise comparisons belong to the RMSE rows; tau is per-graph weighted.
    ("drug-4", "reported", "0.51"): {"n": "1237", "n_unit": "ligands(按 FEP 图加权)",
                                     "note_add": "核对者更正分母：τ 按每张 FEP 图的 ΔG 排序加权，13,732 只属两两 RMSE 行。"},
    # drug verifier: store the exact square-root conversion instead of an R² inside a Pearson ladder.
    ("drug-2", "ceiling", "0.81"): {"role": "reference", "level": "B", "value": "0.90", "condition": "ChEMBL 由最大 R²=0.81 取正平方根 r≈0.90", "note": "推导的参考值，非 CASF 独立重复，不能用来算模型剩余差距。"},
    # audit: cross-subfield duplicate notes (protein-6 = drug-1 = same paper/values).
    ("drug-1", "reported", "1.046"): {"value": "1.1280", "method": "Pafnucy（重训）", "condition": "PDBbind 原划分，五次 RMSE 的均值", "location": "Fig. 3ab 源表，V4:Z4 与 AB4", "n_unit": "测试复合物", "note": "protein-6 和 drug-1 为同一组数据。表 1 中对预测集成后评分的 1.046 不能同逐次 RMSE 的均值相减。更换训练集也改变了训练量和冗余度。"},
    ("drug-1", "corrected", "1.484"): {"value": "1.4836", "method": "Pafnucy（重训）", "condition": "CleanSplit，去除 711 个潜在泄漏与 1451 个训练冗余，五次 RMSE 的均值", "location": "Fig. 3ab 源表，V10:Z10 与 AB10", "n_unit": "测试复合物", "note": "protein-6 和 drug-1 为同一组数据。表 1 中对预测集成后评分的 1.046 不能同逐次 RMSE 的均值相减。更换训练集也改变了训练量和冗余度。"},
    # Kalliokoski et al., Methods: paired differences converted to single-measurement SD.
    ("drug-1", "ceiling", "0.54"): {"role": "reference", "level": "C", "condition": "异质公开 pKi 测量不确定度 σ，ChEMBL v12", "location": "Kramer 2012 摘要，另见 10.1371/journal.pone.0061007 Table 3 后的比较段", "note": "Kalliokoski 等将除以 √2 后的 0.47 与此前未截断的 0.54 比较。非 CASF 同批测量，不作为重复差 RMSE。"},
    ("drug-1", "ceiling", "0.68"): {"role": "reference", "level": "C", "n": "", "n_unit": "截断后分母未核实", "condition": "异质公开 pIC50 单次测量 σ，作者已做 √2 换算", "location": "Methods 误差定义段，Results ΔpIC50 阈值 2.5 段", "note": "0.68 为单次估计。20,356 对为筛选后规模，非截断后有效分母。不能从 CASF 的 RMSE 中扣除。"},
    # audit P1-12: drug-5 more_data 2.5 is a lower bound, not a measured point.
    ("drug-5", "more_data", "2.5"): {"note_add": "终审：此值为原文中各企业内部数据不少于 2.5 倍改善的下界声明，非精确测量点。"},
    # drug verifier: full text is paywalled; the abstract supports the ranges, T015 the exact counts.
    # audit P1-13: drug-6 rows are clinical-stage success rates, not model evaluation metrics.
    ("drug-6", "reported", "87.5"): {"access": "abstract", "note_add": "核对者：全文付费墙。摘要载 80–90% 区间；21/24 仅由本项目 T015 锚点支持。终审：此行为临床阶段转化统计，非模型预测评估。"},
    ("drug-6", "reported", "40"): {"access": "abstract", "note_add": "核对者：全文付费墙。摘要载约 40% 且样本有限；4/10 仅由本项目 T015 锚点支持。终审：此行为临床阶段转化统计，非模型预测评估。"},
    # preclinical verifier: the "reported" rows are naive baselines, not the same method, so the
    # protocol's inflation cannot be computed from them.
    ("preclinical-2", "reported", "0.736"): {"level": "C", "note_add": "核对者：此行为零特征基线而非同一模型，按规则不计人为水分，降为 C 级。"},
    ("preclinical-2", "reported", "0.675"): {"level": "C", "note_add": "核对者：此行为仅药物均值基线而非同一模型，按规则不计人为水分，降为 C 级。"},
    # audit P1-13: preclinical-2 corrected rows use normalized R² (drug/cell-line means subtracted),
    # while reported rows (#50-51, now C) use raw naive R². Not same metric → corrected also C.
    ("preclinical-2", "corrected", "0.11"): {"level": "C", "note_add": "终审：此行为归一化 R²（LCO 设计），与 reported 行的 raw R² 不同指标，降为 C 级。"},
    ("preclinical-2", "corrected", "0.19"): {"level": "C", "note_add": "终审：此行为归一化 R²（LTO 设计），与 reported 行的 raw R² 不同指标，降为 C 级。"},
    ("preclinical-2", "corrected", "0.08"): {"level": "C", "note_add": "终审：此行为归一化 R²（LDO 设计），与 reported 行的 raw R² 不同指标，降为 C 级。"},
    ("preclinical-2", "corrected", "0"): {"level": "C", "note_add": "终审：此行为归一化 R²（严格 LDO），与 reported 行的 raw R² 不同指标，降为 C 级。"},
    # audit P1-8: preclinical-9 ceiling is a power calculation, not a repeat measurement.
    ("preclinical-9", "corrected", "43"): {"note": "跨实验室复现 42/97。发表选择、样本及实验室差异不能分离。"},
    ("preclinical-9", "ceiling", "87"): {"role": "reference", "note": "原效应量准确假设下的功效期望，非实测。43% 与 87% 不能拆成测量和剩余两种误差。"},
    # audit P1-12: preclinical-1 more_data rows are power-law extrapolations.
    ("preclinical-1", "more_data", "0.0302"): {"note_add": "终审：此值为幂律外推估计（非实测增量），仅作方向参考。"},
    ("preclinical-1", "more_data", "0.0495"): {"note_add": "终审：此值为幂律外推估计（非实测增量），仅作方向参考。"},
    # audit P1-13: preclinical-1 corrected 0.56 uses a within-drug statistic, not global Pearson.
    ("preclinical-1", "corrected", "0.56"): {"level": "C", "note": "同一 LPO 预测改为药物内分组相关，与全局相关不同，禁止相减。"},
    # audit P2-16: preclinical-1 ceiling 0.28 stale note about 'pending verification'.
    ("preclinical-1", "ceiling", "0.28"): {"note_add": "终审：作者原文 'respectively' 的归属已按上下文推断为 IC50=0.28、AUC=0.35（核对者同意此读法但原文自相矛盾）。"},
    # audit P1: protein-3 ceiling 90 missing n.
    ("protein-3", "ceiling", "90"): {"role": "reference", "note": "作者按历届趋势线截距给出的约数。不同目标集合，无独立重复或可计算的置信区间。"},
    # single-cell verifier: pairing the DE-overlap value with ladder 11's absolute-Pearson report
    # is a metric swap, so direction only.
    ("single_cell-12", "corrected", "0.56"): {"level": "C", "note_add": "核对者：与 single_cell-11 的报告值配对属跨指标比较，降为 C 级。图 2F 注的 0.605 为中位数，与正文均值 0.56 是两个统计量。"},
    ("single_cell-10", "corrected", "-0.068(中位)"): {"level": "C",
        "note_add": "核对者：校准同时更换了指标（Pearson(Δ)→R²w(Δ)），与旧指标数值的任何配对只作方向参考。终审降级：指标已换，C 级。"},
    ("single_cell-15", "corrected", "0.73"): {"level": "C", "n_unit": "留出扰动（低 CIN z<0，高 CIN z>2）", "note": "图 5e 和正文。无相同口径的报告值可配对。"},
    ("preclinical-1", "corrected", "0.89"): {"level": "C", "note": "细胞系内分组与全局相关统计口径不同，禁止相减。"},
    ("preclinical-3", "corrected", "0.29"): {"level": "B", "note": "拆分任务和超参调优同时改变，不能单独归给泄漏。"},
    ("protein-1", "reported", "72"): {"note": "原判据，另见同一批样本上收紧成功定义的描述性对照。"},
    ("protein-1", "corrected", "47"): {"level": "C", "condition": "Astex 同样本改用 RMSD 达标且通过全部物理检查", "note": "成功事件变为联合判据。可描述被新增要求筛去的比例，不作为同指标校正。"},
    ("protein-1", "corrected", "56"): {"level": "C", "condition": "Astex 同样本改用 RMSD 达标且通过全部物理检查", "note": "成功事件变为联合判据。可描述被新增要求筛去的比例，不作为同指标校正。"},
    ("protein-1", "corrected", "12"): {"condition": "另一测试集 PoseBusters Benchmark，PB-valid 解释来自上下文", "note": "测试集已变，无法单独估计去泄漏贡献。"},
    ("protein-1", "corrected", "58"): {"condition": "另一测试集 PoseBusters Benchmark，文中该数适用于两种判据", "note": "与 Astex 样本不同，仅作并列。"},
    ("single_cell-11", "ceiling", "0.975(中位; q25 0.97, q75 0.98)"): {"note": "匹配条件和不匹配条件的跨板相关中位数为 0.975、0.915。两组中位数之差不能当作动态范围，不与另一研究中的模型报告值直接比较。"},
    ("drug-3", "ceiling", "0.33"): {"role": "reference", "level": "B", "condition": "同一检测内技术重复的两读数差，按 √2 × 0.23 估计", "note": "350 个化合物、15 项检测的报告 SD 均方根为 0.23。假设高斯误差得到 0.33，与跨检测 0.91 分列。"},
    ("drug-1", "reported", "1.223"): {"level": "B", "value": "1.2226", "condition": "Fig. 5 相同汇总方式，原训练集", "location": "Fig. 5 源表 GEMS Models BB30", "note": "配置编号有变化，只并列。显式区分图 3 与图 5 数字，子集分析见 results/casf.md。"},
    ("drug-1", "corrected", "1.308"): {"level": "B", "value": "1.2748", "condition": "Fig. 5 相同汇总方式，CleanSplit", "location": "Fig. 5 源表 GEMS Models BB69", "note": "配置编号有变化，只并列。显式区分图 3 与图 5 数字，子集分析见 results/casf.md。"},
    ("drug-1", "corrected", "1.362"): {"location": "Fig. 3ab 源表 AB11", "note": "同图原划分 1.316（AB5），两组值和 5 次运行见 results/casf.md。"},
    ("drug-2", "corrected", "0.746"): {"value": "0.7462", "location": "Fig. 3ab 源表 N10", "note": "同口径报告值及运行数据见 results/casf.md。"},
    ("drug-2", "corrected", "0.78"): {"value": "0.7796", "location": "Fig. 3ab 源表 N11", "note": "同口径报告值及运行数据见 results/casf.md。"},
    ("drug-2", "corrected", "0.803"): {"level": "B", "location": "Fig. 3ab 源表 N9", "note": "同图原划分相关 0.8130。配置随训练条件改变，不作为严格配对。"},
    ("drug-3", "reported", "1.25"): {"condition": "FEP+ 回顾性基准，按各图的配体数加权", "note": "表 3 给 1.25，图 3 附近一处正文写 1.26。采用表值及该行区间 [1.17, 1.33]。未给同样本的前瞻对照。"},
    ("drug-3", "ceiling", "0.91"): {"condition": "跨检测相对结合自由能的两两 RMSE，62 对检测", "note": "表 3 的区间为 [0.83, 1.11]。表 4 按检测类型分为 26、30、6 对。与 FEP 基准所用对象不同。"},
    ("drug-3", "ceiling", "0.79"): {"note": "去掉截断值前后 RMSE 降 0.06，测量对数由 528 变为 324。样本组成改变，无法单独估计截断的作用。"},
    ("drug-4", "ceiling", "0.71"): {"note": "表 3 的区间为 [0.65, 0.74]。作者报告跨检测的排序相关高于 FEP 基准。对象不同，不能当作预测极限。"},
    ("preclinical-4", "corrected", "0.507"): {"note": "站点分折后接近随机。分折同时改变训练与测试构成，不能把全部降幅归因于站点签名。"},
    ("single_cell-14", "ceiling", "0.94"): {"note": "RPE1 对应值 0.87。生长表型与表达谱的任务、样本和重复设计都不同，两者不能直接定量对比。"},
    ("drug-5", "ceiling", "0.71"): {"note": "自动清洗后仅余 340 个点，48% 相差超过 0.3 log。保留样本不同。"},
    ("drug-5", "ceiling", "0.27"): {"note": "进一步排除问题检测后，保留样本和 Kendall τ 同时变化。见 H005。"},
}


def apply_patches(rows):
    used = set()
    histology = {f"preclinical-{i}" for i in range(4, 9)}
    for r in rows:
        if r["ladder_id"] in histology:
            r["n_unit"] = "正文给出的任务样本量"
            if r["role"] == "reported":
                r["condition"] = "按结局分层的标准交叉验证，允许同站点进入不同折"
            else:
                r["condition"] = "同一站点样本进入同一折，并平衡结局标签"
        if r["ladder_id"] == "drug-5":
            r["task"] = "ChEMBL 独立检测间的一致性"
        key = (r["ladder_id"], r["role"], r["value"])
        patch = PATCHES.get(key)
        if patch:
            if key in used:
                raise ValueError(f"非唯一修订键 {key}")
            used.add(key)
            for column, text in patch.items():
                if column == "note_add":
                    r["note"] = (r["note"] + " " if r["note"] else "") + text
                else:
                    r[column] = text
    return used


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", help="收集目录，含 <subfield>.csv 与 <subfield>_check.csv")
    parser.add_argument("--check", action="store_true", help="只检查合并结果")
    args = parser.parse_args()
    source = Path(args.source)
    rows, copied = [], HERE / "data" / "collected"
    if not args.check:
        copied.mkdir(exist_ok=True)
    for name in SUBFIELDS:
        table, check = source / f"{name}.csv", source / f"{name}_check.csv"
        for path in (table, check):
            if not path.exists():
                sys.exit(f"缺 {path}")
            dest = copied / path.name
            if not args.check and path.resolve() != dest.resolve():
                shutil.copy(path, dest)
        with table.open(encoding="utf-8-sig", newline="") as f:
            got = list(csv.DictReader(f))
        with check.open(encoding="utf-8-sig", newline="") as f:
            verdicts = list(csv.DictReader(f))
        if len(got) != len(verdicts):
            sys.exit(f"{name}: 取数 {len(got)} 行与核对 {len(verdicts)} 行不符")
        rows += got
    used = apply_patches(rows)
    unused = set(PATCHES) - used
    if unused:
        sys.exit(f"补丁未命中: {sorted(unused)}")
    out = HERE / "data" / "ladders.csv"
    stream = io.StringIO()
    writer = csv.DictWriter(stream, FIELDS, lineterminator="\n", extrasaction="ignore")
    writer.writeheader()
    writer.writerows(rows)
    if args.check:
        if out.read_text(encoding="utf-8") != stream.getvalue():
            sys.exit("ladders.csv 与原始四表合并结果不符")
    else:
        out.write_text(stream.getvalue(), encoding="utf-8", newline="\n")
    print(f"ladders.csv {len(rows)} 行，补丁 {len(used)} 处")


if __name__ == "__main__":
    main()
