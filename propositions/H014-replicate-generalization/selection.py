"""Transfer the model choice, not fitted predictions, between H014 panels. Offline."""
import argparse
import csv
import math
import runpy
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from statistics import fmean

HERE = Path(__file__).resolve().parent
G = runpy.run_path(str(HERE / "external/analyze.py"))
MODELS = G["MODELS"]


def source():
    arms = defaultdict(dict)
    with (HERE / "results/queries.csv").open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            b, k, m = int(r["source_batch"]), int(r["k"]), r["model"]
            group = arms[m, k]
            key = b, r["cell"], r["drug"]
            if key in group:
                raise ValueError("主面板查询重复")
            v = tuple(float(r[name + "_mse"]) for name in ("heldout", "exposed", "mixed"))
            if not math.isclose(v[2], v[0] + k/10*(v[1]-v[0]), abs_tol=2e-12):
                raise ValueError("主面板的混合概率不符")
            group[key] = v
    keys = arms["3NN", 8].keys()
    if len(keys) != 780 or len(arms) != 6 or any(g.keys() != keys for g in arms.values()):
        raise ValueError("主面板范围不符")
    return {spec: tuple(map(fmean, zip(*g.values()))) for spec, g in arms.items()}


def choose(losses, k, candidates=MODELS):
    """Order is fixed in advance for exact ties. No external scores are passed in."""
    return tuple(min(candidates, key=lambda m: losses[m, k][arm]) for arm in (0, 2))


def compare(groups, choices, k, arm="clean"):
    a, b = choices
    pairs = [(g[a, k][arm], g[b, k][arm]) for g in groups]
    x, y = map(fmean, zip(*pairs))
    return x, y, y/x - 1, sum(u < v for u, v in pairs), sum(u > v for u, v in pairs)


def winners(risks):
    """Only report intersections on the lower envelope of expected losses."""
    cuts = {0., 1.}
    for a, b in combinations(risks.values(), 2):
        x, y = a[0]-b[0], a[1]-b[1]
        if x*y < 0:
            cuts.add(x / (x-y))
    pieces = []
    ordered = sorted(cuts)
    for left, right in zip(ordered, ordered[1:]):
        q = (left + right) / 2
        best = min(risks, key=lambda m: (1-q)*risks[m][0] + q*risks[m][1])
        if pieces and pieces[-1][2] == best:
            left = pieces.pop()[0]
        pieces.append((left, right, best))
    return pieces


def report():
    results = source()
    choices = {k: choose(results, k) for k in (4, 8)}
    data, _ = G["load"]()
    lines = ["# H014 · 在一个面板上选方法，换个面板会多付出多少误差？", "",
             "在看过两个面板的汇总后提出的事后检验。只让 [eLife 面板](report.md)的平均 MSE 决定"
             "选哪种预测规则。在 [GDSC](../external/README.md) 上重新从本组训练标签作预测。"
             "不搬用原模型参数、预测值或误差量纲。所有评估均在两平台方向间等权平均。", "",
             "## 第一步，在 eLife 上分别选择", "",
             "| 目标标签数 | 严格留出选择 A | A 在严格留出上的 MSE | 允许重叠选择 B | B 在允许重叠上的 MSE |",
             "| ---: | --- | ---: | --- | ---: |"]
    for k, (a, b) in choices.items():
        lines.append(f"| {k} | {a} | {results[a,k][0]:.6f} | {b} | {results[b,k][2]:.6f} |")
    lines += ["", "候选为三近邻、单近邻和训练标签均值，以各自验证条件下误差最小者入选。"
              "B 的命中概率是 4/10 或 8/10。两列 MSE 用途不同，不能直接相减计算选择代价。", "",
              "## 第二步，统一在 GDSC 未见组合上比较", "",
              "主终点为 LN_IC50。相对变化为两种规则在同一外部目标上的平均 MSE 之比 B/A 减一。"
              "正值表示按允许重叠的评估选择更差。末两列只比较每组的方向。", "",
              "| 终点 | 外部候选 | k | A 的 MSE | B 的 MSE | 相对变化 | B 更差组数 | B 更好组数 |",
              "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |"]
    controls = []
    for t in ("ln", "auc"):
        for d, label in (("H014", "十个一组"), ("alternate", "重新分组"),
                         ("same_id", "仅 23 个编号相同的药物"), ("all", "716 个全池")):
            groups = [G["values"](data, t, d, subset=[i]) for i in G["blocks"](d)]
            for k in (4, 8):
                a, b, diff, worse, better = compare(groups, choices[k], k)
                lines.append(f"| {t} | {label} | {k} | {a:.6f} | {b:.6f} | {diff:+.2%} | "
                             f"{worse}/{len(groups)} | {better}/{len(groups)} |")
            if d == "H014":
                nn = choose(results, 8, ("3NN", "1NN"))
                for label2, selection, arm in (("去掉均值候选，仍预测未见组合", nn, "clean"),
                                               ("改为预测同组合的另一次读数", choices[8], "seen")):
                    a, b, diff, _, _ = compare(groups, selection, 8, arm)
                    controls.append(f"| {t} | {label2} | {selection[0]} | {selection[1]} | "
                                    f"{a:.6f} | {b:.6f} | {diff:+.2%} |")
    lines += ["", "## 改变候选方法和外部任务", "",
              "仍在十个一组的原分组上固定 8 个标签。第二种检查令外部训练集必含同组合的另一平台读数。", "",
              "| 终点 | 改变 | A | B | A 的 MSE | B 的 MSE | 相对变化 |",
              "| --- | --- | --- | --- | ---: | ---: | ---: |", *controls, "",
              "4 个标签时两条规则挑出同一方法，因此没有选择代价。8 个标签时，"
              "对未见组合更好的选择在同组合重复预测上反而更差。"
              "选哪个方法要看将来会遇到什么对象。这里转移的是 eLife 的选择规则，"
              "与在 GDSC 上直接重排名是两个问题。两个面板的终点和量程不同，药物和平台也可能有共同来源。"
              "严格留出限于发布表，无法排除平台内部联合拟合的影响。分组不是独立验证项目，结果不代表前瞻表现。", "",
              "## 在每个面板上直接比较三种方法", "",
              "这里重新使用各面板自己的分数。假设对每个查询，训练标签含同一组合的概率均为 q。"
              "分别求三条预期 MSE 直线的交点，在相邻交点间比较全部方法，仅保留最优方法真的变化的分界。"
              "分界处相邻两种方法打平，端点显示到百分比小数后两位。", "",
              "| 评价面板 | 4 个标签时各方法领先的 q 范围 | 8 个标签时各方法领先的 q 范围 |",
              "| --- | --- | --- |"]
    panels = [("eLife", results)]
    for t in ("ln", "auc"):
        for d, label in (("H014", "十个一组"), ("all", "全池")):
            by_method = G["values"](data, t, d)
            panels.append((t + " · " + label, {key: (v["clean"], v["seen"]) for key, v in by_method.items()}))
    for name, scores in panels:
        cells = []
        for k in (4, 8):
            spans = winners({m: scores[m, k][:2] for m in MODELS})
            cells.append(" → ".join(f"{m}（{l:.2%} 至 {r:.2%}）" for l, r, m in spans))
        lines.append(f"| {name} | {cells[0]} | {cells[1]} |")
    lines += ["", "在 LN_IC50 上，即使单近邻能在强制重叠时胜过均值，三近邻仍然更好。"
              "这些分界是同一批观测的条件均值交点，不带抽样置信度。改变终点、候选范围或命中与查询对象的相关性，"
              "都可能移动分界。", "",
              "由 [selection.py](../selection.py) 从[主面板查询](queries.csv)和[外部分组误差](../external/errors.csv)生成。", ""]
    return "\n".join(lines)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    text = report()
    path = HERE / "results/selection.md"
    if args.check:
        if path.read_text(encoding="utf-8") != text:
            raise ValueError("选择分析报告与复算不符")
    else:
        path.write_text(text, encoding="utf-8", newline="\n")
    print("H014 外部选择分析通过")
