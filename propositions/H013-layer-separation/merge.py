"""Build data/ladders.csv from the four collection CSVs, applying the verifiers' corrections.

Inputs live in the collection folder (first positional argument): <subfield>.csv from the
extractors and <subfield>_check.csv from the independent verifiers. Every patch below cites
the verifier finding it implements; the originals are copied unchanged into data/collected/.
"""
import argparse
import csv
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
    ("protein-4", "ceiling", "0.73"): {"n": "122", "note_add": "核对者更正分母：加权对应 122。为模型层面的噪声重抽样估计，非重复测量。"},
    # protein verifier: the denominators of the 92% and 87% are not stated exactly.
    ("protein-5", "reported", "92"): {"n": "", "note_add": "核对者：分母未明示，2,600 为输入系统数，AF3 实际打分 2,409。"},
    ("protein-5", "corrected", "87"): {"n": "", "n_unit": "聚类代表（Fig 3c：总 1,017 簇 / 789 公共子集）",
                                      "note_add": "核对者：图例未写明用 1,017 个簇还是 789 个公共子集。"},
    # protein verifier: 0.47 is stated by the paper, but the extractor's derivation was wrong.
    ("protein-6", "ceiling", "0.47"): {
        "condition": "异质公共pKi数据对间差sigma除√2得单值不确定度0.47（除前约0.66）；0.68属pIC50对间差sigma未除√2",
        "note_add": "核对者更正推导：0.47 为原文所述 pKi 对间 σ 除以 √2 后的单值不确定度（除前约 0.66）；0.68 属 pIC50 且未除 √2。终审：原 condition 误述推导，已更正。"},
    ("protein-6", "reported", "1.046"): {
        "note_add": "终审：与 drug-1 reported 为同一论文同一数值（DOI、值、n 均相同），水分仅计一次。"},
    ("protein-6", "corrected", "1.484"): {
        "method": "Pafnucy（Graber等按原作者流程以PDBbind v2020重训）",
        "note_add": "终审：与 drug-1 corrected 为同一数据，水分仅计一次。注释中引用的 drug-1/drug-2 反例数值已在各自阶梯独立计入，不重复计数。"},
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
    ("drug-2", "ceiling", "0.81"): {"value": "0.90", "note_add": "核对者：原文摘要给最大可达 R²=0.81，此处存 r=√0.81=0.90（精确换算），保持 B 级。终审：差值仅为 B 级平行读数；原 note 中'不计算精确差值'已由拆层表 B 级标注体现。"},
    # audit: cross-subfield duplicate notes (protein-6 = drug-1 = same paper/values).
    ("drug-1", "reported", "1.046"): {
        "note_add": "终审：与 protein-6 reported 为同一数据。"},
    ("drug-1", "corrected", "1.484"): {
        "note_add": "终审：与 protein-6 corrected 为同一数据，水分 0.438 仅计一次。"},
    # audit: Kalliokoski/Kramer sigma is pair-level (RMSE-equivalent), not single-measurement.
    ("drug-1", "ceiling", "0.54"): {
        "condition": "跨实验室/混源: ChEMBL v12公开Ki数据独立重复测量, 对间差标准差(pKi); Kramer等2012",
        "note_add": "终审：Kramer SD 0.54 为重复对 pKi 差值分布标准差（对级），直接可与 RMSE 比较。原条件字段误写为'单次测量不确定度标准差'。"},
    ("drug-1", "ceiling", "0.68"): {
        "condition": "跨实验室/混源: ChEMBL公开IC50数据独立重复测量, 对间差sigma(pIC50); Kalliokoski等2013由ΔpIC50(阈值2.5)直接估计",
        "note_add": "终审：sigma 0.68 为重复对 pIC50 差值分布的 sigma（对级），与上行同口径。原条件字段误写为'单次测量不确定度标准差'。"},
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
    ("preclinical-9", "corrected", "43"): {"note_add": "终审：此行与 ceiling 的差距（44）包含原始效应量的膨胀成分，不能全归自然复杂度。"},
    ("preclinical-9", "ceiling", "87"): {"note_add": "终审：此值为假设原始效应量正确时的统计功效计算（非实测），作为期望值参考而非重复测量上限。"},
    # audit P1-12: preclinical-1 more_data rows are power-law extrapolations.
    ("preclinical-1", "more_data", "0.0302"): {"note_add": "终审：此值为幂律外推估计（非实测增量），仅作方向参考。"},
    ("preclinical-1", "more_data", "0.0495"): {"note_add": "终审：此值为幂律外推估计（非实测增量），仅作方向参考。"},
    # audit P1-13: preclinical-1 corrected 0.56 uses a within-drug statistic, not global Pearson.
    ("preclinical-1", "corrected", "0.56"): {"note_add": "终审：此行统计量为组内（药物内）Pearson 中位数，与 reported 行的全局 Pearson 0.91 不同口径。"},
    # audit P2-16: preclinical-1 ceiling 0.28 stale note about 'pending verification'.
    ("preclinical-1", "ceiling", "0.28"): {"note_add": "终审：作者原文 'respectively' 的归属已按上下文推断为 IC50=0.28、AUC=0.35（核对者同意此读法但原文自相矛盾）。"},
    # audit P1: protein-3 ceiling 90 missing n.
    ("protein-3", "ceiling", "90"): {"note_add": "终审：此值为历届 CASP 趋势线 Y 轴截距（作者估计），非直接测量；无明确分母（覆盖多届 CASP 的不同目标集合）。"},
    # single-cell verifier: pairing the DE-overlap value with ladder 11's absolute-Pearson report
    # is a metric swap, so direction only.
    ("single_cell-12", "corrected", "0.56"): {"level": "C", "note_add": "核对者：与 single_cell-11 的报告值配对属跨指标比较，降为 C 级。图 2F 注的 0.605 为中位数，与正文均值 0.56 是两个统计量。"},
    ("single_cell-10", "corrected", "-0.068(中位)"): {"level": "C",
        "note_add": "核对者：校准同时更换了指标（Pearson(Δ)→R²w(Δ)），与旧指标数值的任何配对只作方向参考。终审降级：指标已换，C 级。"},
    ("single_cell-15", "corrected", "0.73"): {"level": "C",
        "note_add": "核对者：原文图 5e 为 z<0（严格小于），条件字段中 z≤0 系转录滑笔；该行无同指标报告值可配对，不作水分减法。终审降级：无配对，C 级；条件中 z≤0 应为 z<0。"},
}


def apply_patches(rows):
    used = set()
    for r in rows:
        key = (r["ladder_id"], r["role"], r["value"])
        patch = PATCHES.get(key)
        if patch:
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
    args = parser.parse_args()
    source = Path(args.source)
    rows, copied = [], HERE / "data" / "collected"
    copied.mkdir(exist_ok=True)
    for name in SUBFIELDS:
        table, check = source / f"{name}.csv", source / f"{name}_check.csv"
        for path in (table, check):
            if not path.exists():
                sys.exit(f"缺 {path}")
            shutil.copy(path, copied / path.name)
        got = list(csv.DictReader(table.open(encoding="utf-8-sig", newline="")))
        verdicts = list(csv.DictReader(check.open(encoding="utf-8-sig", newline="")))
        if len(got) != len(verdicts):
            sys.exit(f"{name}: 取数 {len(got)} 行与核对 {len(verdicts)} 行不符")
        rows += got
    used = apply_patches(rows)
    unused = set(PATCHES) - used
    if unused:
        sys.exit(f"补丁未命中: {sorted(unused)}")
    out = HERE / "data" / "ladders.csv"
    with out.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, FIELDS, lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    print(f"ladders.csv {len(rows)} 行，补丁 {len(used)} 处")


if __name__ == "__main__":
    main()
