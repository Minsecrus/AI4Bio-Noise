"""Recompute GDSC transfer results using the per-group expected errors. No network or NumPy."""
import argparse
import csv
import math
from itertools import product
from pathlib import Path
from statistics import fmean

HERE = Path(__file__).resolve().parent
MODELS = ("3NN", "1NN", "mean")
DESIGNS = ("H014", "alternate", "same_id", "all")


def check(ok, message):
    if not ok:
        raise ValueError(message)


def load():
    data = {}
    with (HERE / "errors.csv").open(encoding="utf8", newline="") as source:
        for r in csv.DictReader(source):
            t, design, model = r["endpoint"], r["design"], r["model"]
            block, train, n, d, k = (int(r[name]) for name in ("block", "source", "cells", "drugs", "k"))
            key = t, design, block, train, model, k
            check(key not in data and n == (716 if design == "all" else 10)
                  and d == (23 if design == "same_id" else 26), "Invalid grouping")
            values = tuple(float(r[v]) for v in ("heldout_mse", "exposed_mse"))
            check(all(math.isfinite(v) and v >= 0 for v in values), "Not an MSE")
            data[key] = values
    for t, design in product(("ln", "auc"), DESIGNS):
        for block, train, method, k in product(blocks(design), (1, 2), MODELS, (4, 8)):
            key = t, design, block, train, method, k
            check(key in data, "Missing cell")
            if method == "1NN":
                # With a self-match this is the direct disagreement of the two platforms.
                check(data[key][1] == data[t, design, block, 3-train, method, 12-k][1], "Pair mismatch")
    check(len(data) == (71*3 + 1)*2*2*3*2, "Extra rows")
    with (HERE / "counts.csv").open(encoding="utf8", newline="") as source:
        counts = list(csv.DictReader(source))
    check([row["complete_models"] for row in counts] == ["716", "0"], "Panel changed")
    return data, counts


def blocks(design):
    return range(1, 2 if design == "all" else 72)


def values(data, endpoint, design="H014", train=(1, 2), subset=None):
    selected = blocks(design) if subset is None else subset
    n = 716 if design == "all" else 10
    out = {}
    for method, k in product(MODELS, (4, 8)):
        a, b = map(fmean, zip(*(data[endpoint, design, g, i, method, k] for g in selected for i in train)))
        out[method, k] = dict(clean=a, seen=b, random=a-(a-b)*k/n, forced80=a-(a-b)*.8)
    return out


def contrast(scores):
    a, b = scores["3NN", 4], scores["3NN", 8]
    gain = a["clean"] - b["clean"]
    bias = b["clean"] - b["random"]
    return bias, gain, gain/(b["clean"]-b["seen"]) if b["clean"] != b["seen"] else math.nan


def reversal(scores):
    one, three = scores["1NN", 8], scores["3NN", 8]
    return one["clean"] > three["clean"] and one["random"] < three["random"]


def range_report(counts, strict):
    labels = {"shared": "全部匹配", "shared_id": "其中同编号", "panel": "完整面板", "panel_id": "面板内同编号"}
    tolerances = (0, 1e-6, .01, .1)
    rows, medians = {}, {}
    with (HERE / "ranges.csv").open(encoding="utf8", newline="") as source:
        for r in csv.DictReader(source):
            key = r.pop("scope"), float(r.pop("rtol"))
            check(key not in rows, "Duplicate range count")
            rows[key] = {k: int(v) for k, v in r.items()}
    with (HERE / "ratios.csv").open(encoding="utf8", newline="") as source:
        for r in csv.DictReader(source):
            name = r.pop("scope")
            check(name not in medians, "Duplicate median")
            medians[name] = [float(r[k]) for k in ("median_min2_min1", "median_max2_max1",
                                                  "median_span1", "median_span2", "median_span2_span1")]
            check(all(math.isfinite(v) and v > 0 for v in medians[name]), "Invalid ratio")
    check(rows.keys() == set(product(labels, tolerances)) and medians.keys() == labels.keys(), "Range grid changed")
    base = rows["shared", 0]
    check(base["drugs"] == int(counts["shared_names"]) and base["pairs"] <= min(
        int(counts["valid1"]), int(counts["valid2"])), "Shared count differs")
    check(base["both_match"] == int(strict["shared_names"]) == 0, "Exact range matches changed")
    for name, drugs in (("panel", int(counts["selected_names"])), ("panel_id", 23)):
        check(rows[name, 0]["drugs"] == drugs and rows[name, 0]["pairs"] == drugs * int(counts["complete_models"]),
              "Wrong panel denominator")
    lines = ["## 量程差异能否用舍入或换算解释", "",
             "发现完全匹配为零后，按相对容差复核。‘全部匹配’在筛选高覆盖药物和完整细胞系之前统计，"
             "‘同编号’另要求跨平台 DRUG_ID 一致。各容差列为上下限同时匹配的组合数。"
             "末列还允许为每个组合单独选一个正倍数，同时缩放该组合的两个端点。", "",
             "| 范围 | 药物数 | 组合数 | 完全相同 | 10⁻⁶ | 1% | 10% | 缩放后 10% |",
             "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for name, label in labels.items():
        initial = prev = rows[name, 0]
        for t in tolerances:
            r = rows[name, t]
            check(all(r[k] == initial[k] for k in ("pairs", "drugs")), "Denominator differs")
            check(all(prev[k] <= v <= r["pairs"] for k, v in r.items()), "Nonmonotone range counts")
            check(0 <= r["both_match"] <= min(r["min_match"], r["max_match"])
                  and max(r["both_match"], r["span_match"]) <= r["rescalable"], "Inconsistent range counts")
            prev = r
        cells = [initial["drugs"], initial["pairs"], *(rows[name, t]["both_match"] for t in tolerances),
                 rows[name, .1]["rescalable"]]
        lines.append(f"| {label} | " + " | ".join(f"{v:,}" for v in cells) + " |")
    for small, big in (("shared_id", "shared"), ("panel", "shared"), ("panel_id", "shared_id"), ("panel_id", "panel")):
        for t in tolerances:
            check(all(v <= rows[big, t][k] for k, v in rows[small, t].items()), "Subset count exceeds parent")
    wide = rows["shared", .1]
    lines += ["", f"在 10% 容差下，全部匹配中下限相近的有 {wide['min_match']:,} 对，"
              f"上限相近的有 {wide['max_match']:,} 对，两者交集为 {wide['both_match']}。"
              "以下按组合计算比值，再分别取中位数。跨度为上限除以下限，平台 1、2 分别指 GDSC1、GDSC2。", "",
              "| 范围 | 下限 2/1 | 上限 2/1 | 平台 1 跨度 | 平台 2 跨度 | 跨度 2/1 |",
              "| --- | ---: | ---: | ---: | ---: | ---: |"]
    for name, label in labels.items():
        lines.append(f"| {label} | " + " | ".join(f"{v:.6f}" for v in medians[name]) + " |")
    lines += ["", "在完整面板上，单一单位换算无法使上下限同时接近。"
              "这些统计只能检验表中数值的相容性，不能判定差异的具体来源。"
              "各容差的单端与跨度计数见[量程表](ranges.csv)，比值见[中位数表](ratios.csv)。", ""]
    return lines


def report():
    data, (counts, strict) = load()
    lines = [
        "# H014 外部面板 · 跨平台检验", "",
        "由[脚本](analyze.py)离线生成。数据出处、筛选边界及下载命令见[复算说明](README.md)。",
        "", "## 对齐范围", "",
        f"两个源表分别为 {int(counts['source1']):,}、{int(counts['source2']):,} 行。排除主分析的 10 个细胞系并做唯一性检查后，"
        f"两表分别余 {int(counts['valid1']):,}、{int(counts['valid2']):,} 行。"
        f"有 {counts['shared_names']} 个同名药物可匹配，按覆盖取前 {counts['selected_names']} 个，双平台完整细胞系 "
        f"{counts['complete_models']} 个。每个平台共 {26*716:,} 个配对读数。"
        f"要求量程上下限同时完全相同时，符合的药名数为 {strict['shared_names']}，无法形成同量程面板。", "",
        *range_report(counts, strict),
        "## 同为十个候选，重叠与覆盖能否分开", "",
        "按十个细胞系分组，共 71 组，尾部 6 个不参与。每个候选都轮流作为测试对象。"
        "训练标签从 10 个候选中均匀无放回抽取时，同组合命中概率为 40% 或 80%。"
        "严格留出固定排除目标，强制重叠固定纳入目标。每组等权，两个平台方向等权。", "",
        "| 终点 | 模型 | 标签数 | 严格留出 MSE | 允许重叠 MSE | 强制重叠 MSE | 允许重叠相对低估 |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: |"]
    for metric in ("ln", "auc"):
        scores = values(data, metric)
        for method, k in product(MODELS, (4, 8)):
            v = scores[method, k]
            lines.append(f"| {metric} | {method} | {k} | {v['clean']:.6f} | {v['random']:.6f} | "
                         f"{v['seen']:.6f} | {1-v['random']/v['clean']:.2%} |")
    lines += ["", "ln 为发布的 LN_IC50，auc 为发布的 AUC。两者分别计算距离和误差，不能跨量纲比较。"
              "下表只看三近邻。正偏差表示严格留出 MSE 高于允许重叠，正改善表示严格留出下从 4 个标签增至 8 个有益。"
              "临界命中率是使八标签偏差恰好等于覆盖改善的概率。", "",
              "| 终点 | 条件 | 八标签偏差 | 覆盖改善 | 临界命中率 | 1NN 反超 3NN |",
              "| --- | --- | ---: | ---: | ---: | --- |"]
    for t in ("ln", "auc"):
        for label, design, train in (("双向", "H014", (1,2)), ("GDSC1 → GDSC2", "H014", (1,)),
                                     ("GDSC2 → GDSC1", "H014", (2,)), ("换分组", "alternate", (1,2)),
                                     ("只留 23 个编号相同的药物", "same_id", (1,2)), ("716 个全池", "all", (1,2))):
            s = values(data, t, design, train)
            b, g, q = contrast(s)
            lines.append(f"| {t} | {label} | {b:+.6f} | {g:+.6f} | {q:.1%} | {'是' if reversal(s) else '否'} |")
    lines += ["", "“反超”要求严格留出时 1NN 比 3NN 的 MSE 高，而同样八标签允许重叠后更低。"
              "全池行使用真实均匀抽样命中率 8/716，其余行使用 8/10。", "",
              "| 十个一组，双向 | 三近邻偏差为正 | 覆盖改善为正 | 偏差大于改善 | 1NN 反超 3NN | 跨平台读数差 RMSE |",
              "| --- | ---: | ---: | ---: | ---: | ---: |"]
    for t in ("ln", "auc"):
        runs = [values(data, t, subset=[i]) for i in blocks("H014")]
        pairs = [contrast(s) for s in runs]
        direct = math.sqrt(values(data, t)["1NN", 8]["seen"])
        lines.append(f"| {t} | {sum(b>0 for b,g,q in pairs)}/71 | {sum(g>0 for b,g,q in pairs)}/71 | "
                     f"{sum(b>g for b,g,q in pairs)}/71 | {sum(map(reversal,runs))}/71 | {direct:.6f} |")
    lines += ["", "十个细胞系一组只是对齐候选规模，分组共享同一批药物、平台与拟合方法。以上为方向计数，"
              "无独立重复或显著性含义。", "", "## 改变候选池规模和命中概率", "",
              "全池 716 个候选固定八个训练标签。q=80% 为人为提高命中概率的压力测试，"
              "q=8/716≈1.12% 是均匀抽样，q=0 才是未见组合。", "",
              "| 终点 | 模型 | q=0 MSE | q=8/716 MSE | q=80% MSE | 自然重叠低估 | 压力测试低估 |",
              "| --- | --- | ---: | ---: | ---: | ---: | ---: |"]
    for t, m in product(("ln", "auc"), MODELS):
        v = values(data, t, "all")[m, 8]
        lines.append(f"| {t} | {m} | {v['clean']:.6f} | {v['random']:.6f} | {v['forced80']:.6f} | "
                     f"{1-v['random']/v['clean']:.3%} | {1-v['forced80']/v['clean']:.2%} |")
    lines += ["", "按 [Sanger 数据说明](https://depmap.sanger.ac.uk/documentation/datasets/drug-sensitivity/)，两个平台分别处理，各平台内共同拟合。"
              "本项目只在拟合结果表上留出，不能保证上游参数排除了目标记录。", "",
              "同组合在另一平台的读数仍携带信息，但检测与拟合条件会变。跨平台读数差不能直接当成测量噪声，"
              "因此不照搬主面板的三批误差分解。", ""]
    return "\n".join(lines)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    path = HERE / "report.md"
    text = report()
    if args.check:
        check(path.read_text(encoding="utf8") == text, "report.md differs")
    else:
        path.write_text(text, encoding="utf8", newline="\n")
    print("H014 GDSC 跨平台分析通过")
