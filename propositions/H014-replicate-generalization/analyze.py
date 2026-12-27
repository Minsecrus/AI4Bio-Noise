"""Cross-batch finite-panel prediction audit. Standard library, offline, deterministic."""
import argparse
import csv
import io
import math
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, permutations, product
from pathlib import Path
from statistics import fmean

HERE = Path(__file__).resolve().parent
MODELS = ("3NN", "1NN", "mean")
BUDGETS = (4, 8)
BATCHES = (1, 2, 3)


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def panel(endpoint="mean"):
    plates, groups = {}, defaultdict(dict)
    with (HERE / "data/plates.csv").open(encoding="utf-8", newline="") as source:
        for row in csv.DictReader(source):
            b, c, d, p = int(row["batch"]), row["cell"], row["drug"], row["plate"]
            ref = float(row["reference_sum"]) / int(row["n_reference"])
            x = float(row["signal_sum"]) / 7
            require(plates.setdefault(p, (b, c, ref)) == (b, c, ref), "板编号混用")
            require(p not in groups[b, c, d], "板内条目重复")
            if endpoint == "median_ref":
                ref = float(row["reference_median"])
            elif endpoint == "median_signal":
                x = float(row["signal_median"])
            else:
                require(endpoint == "mean", "未知终点")
            require(ref > 0 and math.isfinite(x / ref), "无效读数")
            groups[b, c, d][p] = x / ref
    cells = sorted({k[1] for k in groups})
    drugs = sorted({k[2] for k in groups})
    require((len(plates), len(cells), len(drugs)) == (86, 10, 26), "面板变化")
    require(set(groups) == set(product(BATCHES, cells, drugs)), "缺批次或组合")
    for b, c in product(BATCHES, cells):
        expected = {p for p, k in plates.items() if k[:2] == (b, c)}
        require(len(expected) in (2, 3) and all(groups[b, c, d].keys() == expected for d in drugs),
                "技术重复不完整")
    return {k: fmean(v.values()) for k, v in groups.items()}, cells, drugs


@lru_cache(None)
def subsets(n, k, neighbors, exposed, self_rank=0):
    """The query can occur anywhere in the distance ordering. Compress subsets giving the same nearest neighbors."""
    require(1 <= neighbors <= k < n, "非法预算或邻居数")
    freq = defaultdict(int)
    require(0 <= self_rank < n, "自身排名非法")
    for others in combinations([i for i in range(n) if i != self_rank], k - int(exposed)):
        ranks = tuple(sorted((self_rank, *others))) if exposed else others
        freq[ranks[:neighbors]] += 1
    return tuple(freq.items())


def errors(labels, y, z, k, model, self_rank=0):
    """Ranked source labels only. All arms evaluated on exactly the same two targets."""
    m = k if model == "mean" else int(model[0])
    n = len(labels)
    losses = []
    for exposed in (False, True):
        total = sq = 0.0
        for ranks, count in subsets(n, k, m, exposed, self_rank):
            if m == 3:
                p = (labels[ranks[0]] + labels[ranks[1]] + labels[ranks[2]]) / 3
            elif m == 1:
                p = labels[ranks[0]]
            else:
                p = sum(labels[i] for i in ranks) / m
            sq += count * ((p - y) ** 2 + (p - z) ** 2) / 2
            total += count
        losses.append(sq / total)
    clean, seen = losses
    return clean, seen, (clean * (n - k) + seen * k) / n


def neighbors(data, cells, drugs, b, c, d):
    """Only the source batch. All features of the target drug are excluded."""
    distances = [(sum((data[b, c, h] - data[b, i, h]) ** 2 for h in drugs if h != d), i)
                 for i in cells if i != c]
    require(min(distances)[0] > 0, "其他细胞系与目标特征完全重合，须另定同距规则")
    return [c] + [i for _, i in sorted(distances)]


def cross_profiles(data, cells, drugs):
    """Post-hoc control. No identical query vector, third batch for evaluation."""
    ranked = []
    for train, query, test in permutations(BATCHES):
        for c, d in product(cells, drugs):
            distances = sorted((sum((data[query, c, h] - data[train, i, h]) ** 2
                                    for h in drugs if h != d), i) for i in cells)
            require(distances[0][0] > 0, "异批特征完全相同")
            order = [i for _, i in distances]
            rank = order.index(c)
            labels = [data[train, i, d] for i in order]
            y = data[test, c, d]
            for model in MODELS:
                ranked.append((model, train, query, test, c, d, rank + 1,
                               *errors(labels, y, y, 8, model, rank)))
    return ranked


def control_report(ranked, base):
    same = [r for r in ranked if r[0] == "1NN"]
    lines = ["# H014 · 去掉完全相同的查询特征后还会翻转吗？", "",
             "这是发现排名反转后增加的反证检查。仍用原面板，固定 8 个标签。主设计里查询对象和训练库"
             "共用同一批辅助读数，若该组合被抽中，1NN 可按完全相同的特征找回自己。这里把三个名义批次分别"
             "用于训练库、查询对象的辅助特征和测试标签，轮换所有六种顺序。两个特征向量均排除目标药物。", "",
             f"在 {len(same)} 个组合与批次顺序中，同细胞系在全部 10 个候选里排第一的有 "
             f"{sum(r[6]==1 for r in same)} 个（{sum(r[6]==1 for r in same)/len(same):.1%}）。"
             "这是候选库的排名，不是随机抽取后实际命中率。", "",
             "| 模型 | 允许重叠 MSE | 严格留出 MSE | 强制重叠 MSE | 相对低估 |", "| --- | ---: | ---: | ---: | ---: |"]
    metrics = {}
    for model in MODELS:
        rows = [r for r in ranked if r[0] == model]
        a, b, m = [fmean(r[i] for r in rows) for i in (7, 8, 9)]
        metrics[model] = dict(clean=a, seen=b, mixed=m)
        lines.append(f"| {model} | {m:.6f} | {a:.6f} | {b:.6f} | {(a-m)/a:.1%} |")
    for k in ("clean", "seen", "mixed"):
        require(math.isclose(metrics["mean"][k], summary(base["mean", 8])[k], abs_tol=1e-12),
                "不使用特征的均值基线不应改变")
    q = crossing(metrics["1NN"], metrics["3NN"])
    lines += ["", ("1NN 与 3NN 在 0 到 100% 的重叠概率内没有唯一交点。" if q is None else
                   f"1NN 与 3NN 的打平点为 {q:.1%}。"),
              "均值基线不使用特征，换批后应完全不变，已逐列核对。", "",
              "| 训练批 | 查询批 | 测试批 | 严格留出 1NN 减 3NN | 允许重叠 1NN 减 3NN |",
              "| ---: | ---: | ---: | ---: | ---: |"]
    for split in permutations(BATCHES):
        diffs = [fmean(r[i] for r in same if r[1:4] == split) -
                 fmean(r[i] for r in ranked if r[0] == "3NN" and r[1:4] == split) for i in (7, 9)]
        lines.append(f"| {split[0]} | {split[1]} | {split[2]} | {diffs[0]:+.6f} | {diffs[1]:+.6f} |")
    lines += ["", "正差表示 3NN 更好。该对照移除了相同特征向量带来的必然自匹配，"
              "保留了同一对象跨批的相关性。它复用相同的对象和实验，不构成外部验证。", ""]
    return "\n".join(lines)


def evaluate(data, cells, drugs, models=MODELS, batches=BATCHES):
    result = defaultdict(list)
    for b, c, d in product(batches, cells, drugs):
        labels = [data[b, i, d] for i in neighbors(data, cells, drugs, b, c, d)]
        held = [data[t, c, d] for t in batches if t != b]
        y, z = held[0], held[-1]
        for model, k in product(models, BUDGETS):
            clean, seen, mixed = errors(labels, y, z, k, model)
            # Store contributions by source batch and query, never as independent trials.
            result[model, k].append((b, c, d, clean, seen, mixed, (y - z) ** 2 / 4))
    return result


def summary(rows):
    clean, seen, mixed, spread = [fmean(x[i] for x in rows) for i in range(3, 7)]
    require(min(clean, mixed, seen) + 1e-12 >= spread, "误差恒等式不满足")
    return dict(clean=clean, seen=seen, mixed=mixed, spread=spread,
                optimism=clean - mixed, noise=2 * spread, residual=clean - 2 * spread)


def contrast(run, model="3NN"):
    small, large = (summary(run[model, k]) for k in BUDGETS)
    return large["optimism"], small["clean"] - large["clean"]


def partition(small, large, q0, q1):
    """Average both orders of changing label count and the probability of a repeated pair."""
    def loss(row, q):
        return (1 - q) * row["clean"] + q * row["seen"]

    require(0 <= q0 <= 1 and 0 <= q1 <= 1, "无效重叠率")
    total = loss(small, q0) - loss(large, q1)
    by_k = fmean(loss(small, q) - loss(large, q) for q in (q0, q1))
    by_q = [loss(row, q0) - loss(row, q1) for row in (small, large)]
    require(math.isclose(by_k + fmean(by_q), total, abs_tol=1e-12), "路径分解不闭合")
    return total, by_k, fmean(by_q), min(by_q), max(by_q)


def strata(run, keys):
    """Keep the same test targets and neighbors, varying only which errors are averaged."""
    groups = defaultdict(lambda: defaultdict(list))
    for spec, rows in run.items():
        for row in rows:
            groups[tuple(row[i] for i in keys)][spec].append(row)
    return [comparison(group) for group in groups.values()]


def crossing(a, b):
    """Hit probability giving equal expected losses; None if not unique in [0,1]."""
    x, y = a["clean"] - b["clean"], a["seen"] - b["seen"]
    return x / (x - y) if x != y and x * y <= 0 else None


def comparison(run):
    one, three, avg = [summary(run[m, 8]) for m in ("1NN", "3NN", "mean")]
    return (*contrast(run), crossing(one, three), one["clean"] - three["clean"],
            one["mixed"] - three["mixed"], three["clean"] - avg["clean"])


def sensitivities(data, cells, drugs, base):
    for dim, keys in (("cell", cells), ("drug", drugs), ("batch", BATCHES)):
        for removed in keys:
            cc = [c for c in cells if dim != "cell" or c != removed]
            dd = [d for d in drugs if dim != "drug" or d != removed]
            bb = [b for b in BATCHES if dim != "batch" or b != removed]
            # With two batches one target is used per source. No variance estimate here.
            run = evaluate(data, cc, dd, batches=bb)
            yield dim, removed, *comparison(run)
    for b in BATCHES:
        run = {k: [row for row in rows if row[0] == b] for k, rows in base.items()}
        yield "only_source", b, *comparison(run)
    for kind in ("median_ref", "median_signal"):
        yield kind, "all", *comparison(evaluate(*panel(kind)))


def table(header, rows):
    f = io.StringIO()
    wr = csv.writer(f, lineterminator="\n")
    wr.writerow(header.split())
    for row in rows:
        wr.writerow([f"{v:.12f}" if isinstance(v, float) else v for v in row])
    return f.getvalue()


def build():
    data, cells, drugs = panel()
    base = evaluate(data, cells, drugs)
    main = summary(base["3NN", 8])
    delta, gain = contrast(base)
    checks = list(sensitivities(data, cells, drugs, base))
    small = summary(base["3NN", 4])
    observed = small["mixed"] - main["mixed"]
    one, avg = (summary(base[m, 8]) for m in ("1NN", "mean"))
    critical = crossing(one, main)
    require(critical is not None and observed > 0 and gain > 0, "结论变化，须更新解释")
    deleted = [r for r in checks if r[0] in ("cell", "drug", "batch")]
    points = [r[4] for r in deleted if r[4] is not None]
    lines = [
        "# H014 · 允许同组合跨批次出现，能让测试误差降低多少？", "",
        "本研究重新分析 [eLife 60352 附件 3](https://doi.org/10.7554/eLife.60352)，"
        "采用自定义信号和基线。见[设计与公式](../protocol.md)、[取数核对](../data/README.md)。", "",
        f"**三近邻、8 个目标药物标签。** 允许重叠时 MSE 为 {main['mixed']:.6f}，"
        f"严格留出时为 {main['clean']:.6f}。按严格留出为分母，允许重叠使误差低估 "
        f"{delta/main['clean']:.1%}。严格留出下从 4 增至 8 个标签，MSE 改善量为 {gain:+.6f}。", "",
        "## 一批训练，另两批逐一计分", "",
        "26 个药物 × 10 个细胞系。三个名义批次轮流用于训练。86 块板先按批次和细胞系合并，"
        "共 780 个组合与批次的均值。每个标签预算下枚举全部训练子集，先算误差再平均。", "",
        "| 模型 | 标签数 | 允许重叠 MSE | 严格留出 MSE | 强制重叠 MSE | 允许重叠 RMSE | 严格留出 RMSE | 留出减允许 MSE |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for model, k in product(MODELS, BUDGETS):
        r = summary(base[model, k])
        lines.append(f"| {model} | {k} | {r['mixed']:.6f} | {r['clean']:.6f} | {r['seen']:.6f} | "
                     f"{math.sqrt(r['mixed']):.5f} | {math.sqrt(r['clean']):.5f} | {r['optimism']:+.6f} |")
    lines += ["", "允许重叠时命中同一组合的概率为 4/10 或 8/10。强制重叠下，1NN 直接读取同组合在训练批的值，"
              "其 MSE 应等于跨批读数的成对均方差。mean 对所有入选细胞系等权。", "",
              "## 两个可单独推翻的方向", "",
              "| 模型 | k=8 的重叠偏差 | 未见组合从 4 增至 8 的改善 | 两者之差 |",
              "| --- | ---: | ---: | ---: |"]
    for model in MODELS:
        a, g = contrast(base, model)
        lines.append(f"| {model} | {a:+.6f} | {g:+.6f} | {a-g:+.6f} |")
    lines += ["", "两列均以 MSE 为单位。正值分别表示允许重叠时分数乐观、扩大覆盖有益。"
              "各方案的辅助面板固定，标签数指目标药物的训练覆盖。", "",
              "## 新增标签带来的改善有多少能在严格留出时保留", "",
              f"允许重叠下，3NN 从 4 到 8 的 MSE 下降 {observed:.6f}。严格留出保留了 {gain/observed:.1%} 的降幅。"
              f"其余 {1-gain/observed:.1%} 是两种预算下重叠偏差之差（{delta-small['optimism']:.6f}）。"
              "这是两种评估曲线的算术对照，不能归因给单一机制。", "",
              f"在 8 标签处，重叠偏差相当于严格留出覆盖改善的 {delta/gain:.2f} 倍。"
              f"若只调整命中同组合的概率，其他条件不变，概率达到 {gain/(main['clean']-main['seen']):.1%} "
              "时，这两种差值就一样大。", "",
              "### 事后分解，同步改变标签数和重叠概率", "",
              "从 4 个标签、40% 命中到 8 个标签、80% 命中，可以先增加标签再改命中率，也可以反过来。"
              "将两条路径等权平均。固定命中率的增益等于在 60% 命中下多给四个标签的增益。", "",
              "| 模型 | 总降幅 | 固定命中率增加标签 | 只改命中率 | 后者占总降幅 | 两条路径各自的占比范围 |",
              "| --- | ---: | ---: | ---: | ---: | ---: |"]
    for model in MODELS:
        a, b = (summary(base[model, k]) for k in BUDGETS)
        total, fixed, prob, lo, hi = partition(a, b, 4/len(cells), 8/len(cells))
        require(total > 0 and math.isclose(total, a["mixed"] - b["mixed"], abs_tol=1e-12),
                "允许重叠下的降幅不符")
        lines.append(f"| {model} | {total:.6f} | {fixed:+.6f} | {prob:+.6f} | {prob/total:.1%} | "
                     f"{lo/total:.1%} 至 {hi/total:.1%} |")
    lines += ["", "与上一节把命中率固定为零的比较不同，这里固定在两种实际命中率的中点。"
              "当固定命中率下多给标签反而增加误差，另一项可超过总降幅。分摊随路径与参照点变化，无因果解释。", "",
              "## 看到结果后追查排名反转", "",
              "固定 8 个标签，令 q 是训练标签命中目标组合的概率。每个查询内部仍均匀抽样，"
              "期望 MSE 为 (1−q) × 严格留出 MSE + q × 强制重叠 MSE。两条直线相交给出临界概率。", "",
              f"1NN 与 3NN 在 q={critical:.1%} 时打平。低于该点 3NN 更好，高于该点 1NN 更好。"
              f"在 q=0 时，均值基线比 3NN 低 {main['clean']-avg['clean']:.6f}，差距很小。", "",
              f"逐一删除药物、细胞系或批次的 {len(deleted)} 次重算中，"
              f"{sum(r[5]>0 and r[6]<0 for r in deleted)} 次仍见 1NN 与 3NN 的方向翻转。"
              f"{len(points)} 次在 [0,1] 内有交点，范围 {min(points):.1%} 至 {max(points):.1%}。"
              f"严格留出时均值基线优于 3NN 的有 {sum(r[7]>0 for r in deleted)} 次。"
              "这些是删组敏感性结果，不能当作独立验证或区间推断。", "",
              "## 总体方向在多少组上成立", "",
              "保留全部训练候选与特征，只改变测试误差汇总范围，三个训练批次仍等权。"
              "前三个判断针对三近邻。反转要求单近邻在严格留出时比三近邻差，在允许重叠时更好。", "",
              "| 按什么分组 | 组数 | 重叠偏差为正 | 覆盖改善为正 | 偏差大于改善 | 8 标签时两种近邻反转 |",
              "| --- | ---: | ---: | ---: | ---: | ---: |"]
    for name, keys in (("药物和细胞系组合", (1, 2)), ("药物", (2,)), ("细胞系", (1,))):
        groups = strata(base, keys)
        lines.append(f"| {name} | {len(groups)} | {sum(r[0]>0 for r in groups)} | {sum(r[1]>0 for r in groups)} | "
                     f"{sum(r[0]>r[1] for r in groups)} | {sum(r[3]>0 and r[4]<0 for r in groups)} |")
    lines += ["", "总体比较按误差的大小求平均。逐组计数只看正负，组合之间共享特征、板和训练标签。"
              "详见[异批查询对照](cross_profiles.md)和[外部跨平台检验](../external/report.md)。", "",
              "## 测试批的分歧能解释多少误差", "",
              f"两批读数的成对 RMSE 为 {math.sqrt(4*main['spread']):.5f}。以下使用平方单位，同一预测在两个批次上计分。", "",
              "| 严格留出，3NN，k=8 | MSE 或分量 | 占严格留出 MSE |",
              "| --- | ---: | ---: |"]
    for label, val in (("总 MSE", main["clean"]), ("恒等式中两测试批的分歧项", main["spread"]),
                       ("恒等式中预测与双批均值的平方差", main["clean"]-main["spread"]),
                       ("假设独立且同均值时，单批噪声方差估计", main["noise"]),
                       ("同假设下扣除噪声后的剩余量", main["residual"])):
        lines.append(f"| {label} | {val:.6f} | {val/main['clean']:.1%} |")
    require(math.isclose(summary(base["1NN", 8])["seen"], main["spread"] * 4, abs_tol=1e-12),
            "跨批重复与强制重叠 1NN 不一致")
    lines += ["", "前两项分量为代数分解，后两项为另一个依赖假设的分解。两套分量不能相加。"
              "训练噪声、模型和特征局限、覆盖不足与批次漂移仍可能影响剩余量。", "",
              "## 敏感性分析", "",
              "| 改变条件 | 重算次数 | 重叠偏差范围 | 偏差为正 | 覆盖改善范围 | 改善为正 | 偏差大于改善 |",
              "| --- | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for dim, label in (("cell", "删一个细胞系"), ("drug", "删一个药物"), ("batch", "删一个批次"),
                       ("only_source", "仅指定一批训练"), ("median_ref", "对照改用中位数"),
                       ("median_signal", "板内七个读数改取中位数")):
        a, g = zip(*[(x, y) for kind, _, x, y, *_ in checks if kind == dim])
        lines.append(f"| {label} | {len(a)} | {min(a):+.6f} 至 {max(a):+.6f} | {sum(x>0 for x in a)} | "
                     f"{min(g):+.6f} 至 {max(g):+.6f} | {sum(x>0 for x in g)} | {sum(x>y for x,y in zip(a,g))} |")
    lines += ["", "删药物时也从辅助特征删除，删细胞系后按 8/9 的命中率重算。删批次后仅在另两批之间轮换，"
              "不估计噪声分量。各行共用大量数据，范围只描述敏感性。", "",
              "可查[逐项重算](sensitivity.csv)及[逐模型、逐组合误差](queries.csv)。", ""]
    queries = ((model, k, *row) for model, k in product(MODELS, BUDGETS) for row in base[model, k])
    ranked = cross_profiles(data, cells, drugs)
    return {"report.md": "\n".join(lines),
            "cross_profiles.md": control_report(ranked, base),
            "queries.csv": table("model k source_batch cell drug heldout_mse exposed_mse mixed_mse spread", queries),
            "sensitivity.csv": table("condition id optimism_k8 coverage_gain_4_to_8 q_cross_1nn_3nn clean_1nn_minus_3nn mixed_1nn_minus_3nn clean_3nn_minus_mean", checks)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    for name, text in build().items():
        path = HERE / "results" / name
        if args.check:
            require(path.read_text(encoding="utf-8") == text, f"{name} 与重算结果不符")
        else:
            path.parent.mkdir(exist_ok=True)
            path.write_text(text, encoding="utf-8", newline="\n")
    print("H014 核对通过" if args.check else "H014 结果已生成")


if __name__ == "__main__":
    main()
