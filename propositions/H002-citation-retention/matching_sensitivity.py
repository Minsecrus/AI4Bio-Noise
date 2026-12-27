"""Exact sensitivity to the two DOI ordering conventions in H002 (offline)."""
import argparse
import runpy
from bisect import bisect_right
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import permutations
from math import factorial
from pathlib import Path

HERE = Path(__file__).resolve().parent
H = runpy.run_path(str(HERE / "analyze.py"))
require = H["require"]


def prepare():
    cases = H["read"]("cases")
    excluded = H["exclusions"](cases)
    strata = defaultdict(lambda: {"ai": {}, "cancer": {}})
    articles = {}
    for r in cases:
        n, _ = H["pre"](r)
        if n >= H["MIN_PRE"] and r["doi"] not in excluded:
            require(r["doi"] not in articles, "重复 DOI")
            articles[r["doi"]] = r
            strata[r["published"], r["retracted"]][r["group"]][r["doi"]] = n
    return cases, excluded, articles, [g for g in strata.values() if g["ai"]]


def ratio(r):
    """Exact retention to distinguish true ties from roundoff."""
    pre_n = H["pre"](r)[0]
    pub, year = int(r["published"]), int(r["retracted"])
    post_n = H["total"](r, year + 1, H["LAST"])
    return Fraction(post_n * (year - pub - 1), pre_n * (H["LAST"] - year))


def candidates(g):
    """Within a stratum the pre-period denominator is identical for both groups."""
    require(len(g["ai"]) <= len(g["cancer"]), "候选不足以全配")
    out = {}
    for a, n in sorted(g["ai"].items()):
        distances = defaultdict(list)
        for c, m in sorted(g["cancer"].items()):
            distances[abs(n - m)].append(c)
        out[a] = [tuple(distances[d]) for d in sorted(distances)]
    return out


def available(choices, used):
    for tier in choices:
        free = [c for c in tier if c not in used]
        if free:
            return free
    raise ValueError("无剩余配对")


def uniform_pools(options):
    """Uniform draws from disjoint, sufficient pools are invariant to AI order."""
    pools = Counter(tiers[0] for tiers in options.values())
    return (all(n <= len(pool) for pool, n in pools.items())
            and len(set().union(*pools)) == sum(map(len, pools)))


def assignments(options, shuffle_ai, shuffle_ties):
    """Yield every branch of the greedy rule and its probability."""
    order = tuple(sorted(options))
    vary = shuffle_ai and not (shuffle_ties and uniform_pools(options))

    def walk(rest, picked, used, denominator):
        if not rest:
            yield tuple(picked), Fraction(1, denominator)
            return
        a = rest[0]
        free = available(options[a], used)
        if not shuffle_ties:
            free = free[:1]
        for c in free:
            yield from walk(rest[1:], picked + [(a, c)], used | {c}, denominator * len(free))

    for perm in permutations(order) if vary else (order,):
        yield from walk(perm, [], set(), factorial(len(order)) if vary else 1)


def laws(groups, scores, removed, shuffle_ai, shuffle_ties):
    """Strata are independent. Drop the six pairs only after matching all papers."""
    full, kept = [], []
    for options in groups:
        both = [Counter(), Counter()]
        for pairs, prob in assignments(options, shuffle_ai, shuffle_ties):
            diffs = [(a, scores[a] - scores[c]) for a, c in pairs]
            both[0][tuple(sorted(x for a, x in diffs))] += prob
            both[1][tuple(sorted(x for a, x in diffs if a not in removed))] += prob
        require(all(sum(law.values()) == 1 for law in both), "分层概率之和不为 1")
        full.append(both[0])
        kept.append(both[1])
    return full, kept


def cdf(parts, threshold, rank):
    """P(median <= threshold) from the distribution of the count <= threshold."""
    total = {0: Fraction(1)}
    for part in parts:
        counts = Counter()
        for gaps, prob in part.items():
            counts[bisect_right(gaps, threshold)] += prob
        updated = Counter()
        for n, p in total.items():
            for k, q in counts.items():
                updated[n + k] += p * q
        total = updated
    return sum((p for n, p in total.items() if n >= rank), Fraction())


def stats(parts):
    n = sum(len(next(iter(law))) for law in parts)
    require(n % 2 == 1, "中位数算法只适用于奇数样本")
    rank = (n + 1) // 2
    grid = sorted({x for law in parts for gaps in law for x in gaps})
    cache = {}

    def quantile(p):
        lo, hi = 0, len(grid) - 1
        while lo < hi:
            mid = (lo + hi) // 2
            if mid not in cache:
                cache[mid] = cdf(parts, grid[mid], rank)
            if cache[mid] > 0 and cache[mid] >= p:
                hi = mid
            else:
                lo = mid + 1
        return grid[lo]

    return (n, quantile(Fraction(1, 40)), quantile(Fraction(1, 2)),
            quantile(Fraction(39, 40)), quantile(0), quantile(1))


def report():
    cases, excluded, articles, strata = prepare()
    groups = [candidates(g) for g in strata]
    original = {a["doi"]: cs[0]["doi"] for a, cs in H["match"](cases, excluded)}
    drop = {a for a in original if articles[a]["journal"] == H["JAIHC"]
            and articles[a]["retracted"] == "2022"}
    require(len(original) == 31 and len(drop) == 6, "原配对或集中撤稿组改变")
    baseline, tied = {}, {}
    for opts in groups:
        used = set()
        for a in sorted(opts):
            free = available(opts[a], used)
            baseline[a] = free[0]
            used.add(free[0])
            tied[a] = len(free)
    require(baseline == original, "按整数总量复算的 DOI 配对与主分析不一致")
    scores = {k: ratio(r) for k, r in articles.items()}
    rows, minima = [], []
    for label, order, ties in (("原 DOI 顺序", False, False), ("只随机解开并列", False, True),
                               ("只随机 AI 顺序", True, False), ("两者同时随机", True, True)):
        full, rest = laws(groups, scores, drop, order, ties)
        for name, part in (("全部", full), ("剔除 6 对", rest)):
            n, lo, mid, hi, low, high = stats(part)
            minima.append(low)
            rows.append(f"| {label} | {name} | {n} | {float(mid):+.3f} | "
                        f"{float(lo):+.3f} 至 {float(hi):+.3f} | {float(low):+.3f} 至 {float(high):+.3f} |")
    lines = ["# H002 · 同样近的肿瘤对照，选哪一篇会改变结论吗？", "",
             ("**本样本里，换顺序和换并列候选能改变差值大小，不能逆转其方向。** "
              "即使移除集中撤稿组，原规则允许的全部配对方式下，中位差都大于零。"
              if all(minimum > 0 for minimum in minima) else "存在中位差不为正的配对方式，需复核方向。"), "",
             f"按原 DOI 顺序，31 篇 AI 论文中有 {sum(v>1 for v in tied.values())} 篇在轮到自己时有多个等距最近候选。"
             f"其中[集中撤稿组](events.md)占 {sum(tied[a]>1 for a in drop)} 篇。"
             f"共 {len(groups)} 个发表年与撤稿年组合，每层最多 {max(map(len, groups))} 篇 AI 论文。", "",
             "固定候选池，先为全部 31 篇匹配，再剔除指定的 6 对。每种配对取 AI 减肿瘤的留存比差值中位数。"
             "表中各分位数来自配对规则的精确概率分布，保留三位小数。", "",
             "| 选对规则 | 样本 | 对数 | 第 50 百分位 | 第 2.5 至 97.5 百分位 | 全部可能范围 |",
             "| --- | --- | ---: | ---: | ---: | ---: |", *rows, "",
             "**这里改变的是选对规则。** 各行始终使用同一批 AI 论文，没有重抽论文。配对分位区间不能当作总体效应的置信区间。"
             "固定配对后重抽论文的结果见[原分析](report.md)及[集中撤稿复核](events.md)。", "",
             "## 计算方法与边界", "",
             "1. 沿用[原规则](../protocol.md)的标题剔除、Hindawi 排除、撤稿前至少 5 引和截至 2025 年的完整年窗口。"
             "同一层内撤稿前年均引用的分母固定，用整数总引文数之差定位最近者，无放回。核对确定性结果与原配对逐 DOI 相同。",
             "2. 随机处理顺序时，每层 AI 论文的排列等概率。随机解开并列时，每一步在剩余的等距最近者中均匀选择。"
             "只使用年份、撤稿前引文和 DOI 生成分支。没有根据撤稿后留存选择对照。",
             "3. 枚举各层的选择分支并按路径概率加权。若不同最近候选池互不相交且每池足够，随机解开并列等同池内无放回均匀抽取，"
             "再变换 AI 顺序不影响分布。对每个阈值，卷积各层不超过阈值的差值个数。31 对至少 16 个或 25 对至少 13 个时，中位数不超过该阈值。",
             "4. 本项为看过主结果后的敏感性分析，只比较已撤稿论文。未撤稿对照数据仅为原候选子集收集，不能直接推广到全部重新配对。", "",
             "## 原顺序下的具体并列", "",
             "| 原配对号 | AI 论文 DOI | 撤稿年 | 当步等距最近候选数 | 属于集中撤稿组 |",
             "| ---: | --- | ---: | ---: | --- |"]
    for i, a in enumerate(original, 1):
        if tied[a] > 1:
            lines.append(f'| {i} | {a} | {articles[a]["retracted"]} | {tied[a]} | {"是" if a in drop else "否"} |')
    lines += ["", "在仓库根目录离线复核。", "",
              "    python -B -X utf8 propositions/H002-citation-retention/matching_sensitivity.py --check", ""]
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    path = HERE / "results/matching.md"
    text = report()
    if args.check:
        require(path.read_text(encoding="utf-8") == text, "matching.md 与复算结果不同")
    else:
        path.write_text(text, encoding="utf-8", newline="\n")
    print("H002 配对敏感性核对通过" if args.check else "已写入 results/matching.md")


if __name__ == "__main__":
    main()
