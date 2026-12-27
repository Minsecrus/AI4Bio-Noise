"""Post-hoc check of variance between replicate plates and nominal batches in H014."""
import argparse
import csv
import itertools
import math
from collections import Counter, defaultdict
from pathlib import Path
from statistics import fmean, variance

HERE = Path(__file__).resolve().parent
BATCHES = (1, 2, 3)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def terms(groups):
    """Per combination: equal-weight mean over all distinct test-batch pairs."""
    require(len(groups) >= 2 and all(len(g) >= 2 for g in groups), "至少需要两批，每批至少两板")
    within = fmean(variance(g) / len(g) for g in groups)
    across = fmean((x-y)**2 / 2 for x, y in itertools.combinations(map(fmean, groups), 2))
    return across, within, across - within


def average(rows):
    return tuple(map(fmean, zip(*rows, strict=True)))


def equal_two(groups):
    """Exact conditional average over choosing two observed plates from each batch."""
    options = [tuple(itertools.combinations(g, 2)) for g in groups]
    result = average(terms(subset) for subset in itertools.product(*options))
    require(math.isclose(result[2], terms(groups)[2], abs_tol=1e-13), "等板数恒等式失配")
    return result


def read():
    groups, metadata = defaultdict(lambda: defaultdict(dict)), {}
    with (HERE / "data/plates.csv").open(encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f):
            b, p, c, d = (int(r[k]) for k in ("batch", "plate", "cell", "drug"))
            denominator = int(r["reference_sum"]) / int(r["n_reference"])
            require(denominator > 0 and int(r["n_reference"]) == 126, "对照异常")
            info = (b, c, denominator)
            require(metadata.setdefault(p, info) == info, "板号或对照冲突")
            require(p not in groups[c, d][b], "组合内重复板号")
            groups[c, d][b][p] = int(r["signal_sum"]) / 7 / denominator
    require(len(metadata) == 86 and len(groups) == 260, "面板范围发生变化")
    repeats = Counter()
    for (c, d), batches in groups.items():
        require(set(batches) == set(BATCHES), "批次不全")
        for b, g in batches.items():
            require(set(g) == {p for p, v in metadata.items() if v[:2] == (b, c)}, "板号不全")
            repeats[len(g)] += 1
    require(repeats == {2: 104, 3: 676}, "技术重复数异常")
    return {key: tuple(tuple(batches[b].values()) for b in BATCHES) for key, batches in groups.items()}


def match_queries(panel):
    """Each source batch determines a different held-out pair in the original protocol."""
    seen, clean, spread = set(), [], []
    with (HERE / "results/queries.csv").open(encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f):
            if r["model"] != "3NN" or r["k"] != "8":
                continue
            c, d, b = (int(r[k]) for k in ("cell", "drug", "source_batch"))
            require((c, d, b) not in seen and b in BATCHES, "查询重复或批次异常")
            seen.add((c, d, b))
            y, z = [fmean(g) for t, g in zip(BATCHES, panel[c, d]) if t != b]
            stored = float(r["spread"])
            require(abs((y-z)**2/4 - stored) < 5.1e-13, "双测试批分歧项与主分析不一致")
            clean.append(float(r["heldout_mse"]))
            spread.append(stored)
    require(len(seen) == len(panel) * len(BATCHES), "查询缺失")
    return fmean(clean), fmean(spread)


def report():
    panel = read()
    mse, spread = match_queries(panel)
    all_groups = list(panel.values())
    measures = [terms(g) for g in all_groups]
    across, tech, extra = average(measures)
    require(abs(across - 2 * spread) < 1.1e-12, "跨批方差与主分析分歧项不一致")
    cases = [("全部组合，保留原板数", measures),
             ("三批均有三板", [terms(g) for g in all_groups if sum(map(len, g)) == 9]),
             ("有一批只有两板", [terms(g) for g in all_groups if sum(map(len, g)) == 8]),
             ("每批取两板，穷举后平均", [equal_two(g) for g in all_groups])]
    for i, j in itertools.combinations(BATCHES, 2):
        cases.append((f"只用批次 {i}、{j}", [terms((g[i-1], g[j-1])) for g in all_groups]))
    lines = [
        "# H014 · 同批重复板能解释多少跨批分歧？", "",
        "**事后检查。** [Wang 等，eLife 60352](https://doi.org/10.7554/eLife.60352) 的 Methods 中，"
        "Drug screening 小节把同次生成的三板列为技术重复，共有三个批次。Results 报告每个组合有 8 至 9 次测量。"
        "附件 3 的三个批次标记仅作分组，不依日期推算间隔。本文沿用 [H014 的自定义归一化信号](../protocol.md)，"
        "没有复现原文曲线拟合或 IC₅₀ 误差。", "",
        "按 [板内汇总](../data/plates.csv) 计，86 块板对应 2,236 条板与药物记录。"
        "260 个组合各有三个批均值，104 个组合与批次单元有两板，676 个单元有三板。"
        "每个组合、每个批次等权，未按板数加权。", "",
        "## 在相同平方单位下比较", "",
        "对每个组合，记第 b 批的板均值为 m_b，板数为 n_b，同批板读数的样本方差为 s_b²（分母 n_b−1）。", "",
        "- D 为不同批次对的 (m_b−m_c)²/2 的均值，也等于批均值的样本方差。",
        "- W 为各批 s_b²/n_b 的均值，估计技术重复板差异对批均值方差的贡献。",
        "- R = D−W，逐组合计算后再取平均。保留负值，负值个数按组合计。W/D 取两列均值之比。", "",
        "| 范围 | 组合数 | 跨批 D | 批内 W | 差额 R | W/D | R 为负的组合数 |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for name, rows in cases:
        d, w, r = average(rows)
        lines.append(f"| {name} | {len(rows)} | {d:.8f} | {w:.8f} | {r:+.8f} | {w/d:.1%} | "
                     f"{sum(x[2] < 0 for x in rows)} |")
    lines += ["", f"逐条对齐 [3NN、8 标签的 780 条查询](queries.csv) 后，D 等于主分析测试批分歧项 "
              f"{spread:.8f} 的两倍。严格留出 MSE 为 {mse:.8f}，两者的比值 D/MSE 为 {across/mse:.1%}。"
              f"其中 W/MSE 为 {tech/mse:.1%}，R/MSE 为 {extra/mse:.1%}，两项之和为 D/MSE（显示值分别取整）。"
              "恒等式中的分歧项 D/2 与依赖假设的单批方差估计 D 回答不同的问题。", "",
              "## 等板数与解释限制", "",
              "每个批次从已有记录中不放回地取两板，枚举所有取法。先在组合内平均，再对组合等权。"
              "三板组抽两板时，抽样均值的条件方差为 s²(1/2−1/3)，恰等于 W 的预期增量。"
              "所以 D 与 W 同增，R 的均值不变是代数结果。只保留三板完整的组合会改变对象构成，不能据此单独推断缺板的影响。", "",
              "条件于组合和批次，若同批板误差独立、均值为零，批间误差也独立，且缺板不依赖读数，W 可以估计批均值的板内误差方差。"
              "若各批潜在读数围绕共同均值独立变动，R 才可估计额外批间变异。漂移或批内共享误差也会进入 R。"
              "批次仅有三个，同一板上的不同药物还共用对照，组合并非独立重复。负估计反映有限重复的不确定性。"
              "这些结果不能识别生物机制或把 R 解释为不可消除的误差。", "",
              "由 [plate_variation.py](../plate_variation.py) 离线生成。复算使用 "
              "\x60python -B -X utf8 propositions/H014-replicate-generalization/plate_variation.py --check\x60。", ""]
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = report()
    path = HERE / "results/plate_variation.md"
    if args.check:
        require(path.read_text(encoding="utf-8") == result, "板间方差表与复算不符")
    else:
        path.write_text(result, encoding="utf-8", newline="\n")
    print("H014 板间方差核查通过" if args.check else "H014 板间方差表已生成")


if __name__ == "__main__":
    main()
