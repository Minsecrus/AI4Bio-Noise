"""Recompute H002 offline from saved yearly citation counts. Rules are in protocol.md."""
import argparse
import csv
import io
import math
import random
from collections import defaultdict
from pathlib import Path
from statistics import mean, median

HERE = Path(__file__).resolve().parent
YEARS = range(2017, 2027)
LAST, MIN_PRE, CONTROLS, MATCHES = 2025, 5, 5, 3
CALIPER = (0.5, 2.0)
MIN_CITERS, DRAWS, SEED = 5, 10_000, 20261227
JAIHC = "Journal of Ambient Intelligence and Humanized Computing"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(name):
    with (HERE / "data" / (name + ".csv")).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def total(row, first, last):
    return sum(int(row[f"c{y}"]) for y in range(first, last + 1))


def pre(row):
    """Citations and yearly rate in full years between publication and retraction."""
    first, last = int(row["published"]) + 1, int(row["retracted"]) - 1
    count = total(row, first, last)
    return count, count / (last - first + 1)


def retention(row, last=LAST, add=0.0):
    first = int(row["retracted"]) + 1
    return (total(row, first, last) + add) / (last - first + 1) / pre(row)[1]


def match(cases, excluded, rounds=1):
    """Pair each AI paper with its nearest unused cancer paper from the same two years."""
    pool = [c for c in cases if pre(c)[0] >= MIN_PRE and c["doi"] not in excluded]
    strata = defaultdict(list)
    for c in pool:
        if c["group"] == "cancer":
            strata[c["published"], c["retracted"]].append(c)
    ai = sorted((c for c in pool if c["group"] == "ai"), key=lambda c: c["doi"])
    used, found = set(), {c["doi"]: (c, []) for c in ai}
    for _ in range(rounds):
        for c in ai:
            rest = [x for x in strata[c["published"], c["retracted"]] if x["doi"] not in used]
            if rest:
                best = min(rest, key=lambda x: (abs(pre(x)[1] - pre(c)[1]), x["doi"]))
                used.add(best["doi"])
                found[c["doi"]][1].append(best)
    return [x for x in found.values() if x[1]]


def exclusions(cases):
    return {r["doi"] for r in read("exclusions")} | {c["doi"] for c in cases if c["doi"].startswith("10.1155/")}


def cases_needing_controls(cases):
    return [c for ai, cancer in match(cases, exclusions(cases), MATCHES) for c in (ai, *cancer)]


def controls(name="controls"):
    """Nearest controls per case. Name is "controls" (same journal) or "topic_controls"."""
    found, out = defaultdict(list), {r["doi"] for r in read("control_exclusions")}
    for r in read(name):
        if r["doi"] not in out:
            found[r["case_doi"]].append(r)
    return {doi: sorted(rows, key=lambda r: (float(r["distance"]), r["doi"]))[:CONTROLS]
            for doi, rows in found.items()}


def citer_targets():
    cases, matched = read("cases"), controls()
    return sorted({(row["doi"], int(c["retracted"])) for ai, cancer in match(cases, exclusions(cases))
                   for c in (ai, cancer[0]) if c["doi"] in matched for row in (c, *matched[c["doi"]])})


def relative(case, own, last=LAST):
    """Log retention of a retracted paper relative to its controls."""
    return math.log(retention(case, last, 0.5)) - math.log(mean(retention(r, last, 0.5) for r in own))


def interval(values):
    rng = random.Random(SEED)
    draws = sorted(median(rng.choices(values, k=len(values))) for _ in range(DRAWS))
    return median(values), draws[int(DRAWS * 0.025)], draws[int(DRAWS * 0.975) - 1]


def by_journal(items, values):
    """Resample whole AI journals, because pairs from one journal share controls and history."""
    groups = defaultdict(list)
    for (ai, _), value in zip(items, values):
        groups[ai["journal"]].append(value)
    groups, rng = [groups[k] for k in sorted(groups)], random.Random(SEED)
    draws = sorted(median(v for g in rng.choices(groups, k=len(groups)) for v in g) for _ in range(DRAWS))
    return median(values), draws[int(DRAWS * 0.025)], draws[int(DRAWS * 0.975) - 1]


def sign_test(values):
    """Exact two-sided sign test. Ties are dropped."""
    up, down = sum(v > 0 for v in values), sum(v < 0 for v in values)
    tail = sum(math.comb(up + down, k) for k in range(min(up, down) + 1)) / 2 ** (up + down)
    return min(1.0, 2 * tail)


def show(values, digits=2, scale=1.0, transform=lambda x: x, sign=True, found=None):
    form = f"{{:{'+' if sign else ''}.{digits}f}}"
    mid, low, high = (form.format(scale * transform(x)) for x in found or interval(values))
    return f"{mid}（{low} 至 {high}）"


def trend(case, own):
    """Last pre-retraction year against the window mean. Needs two or more full years."""
    def last_year(row):
        return total(row, int(row["retracted"]) - 1, int(row["retracted"]) - 1) / pre(row)[1]
    return last_year(case) - mean(last_year(r) for r in own)


def compute():
    cases, matched, topical = read("cases"), controls(), controls("topic_controls")
    out = exclusions(cases)
    pairs = [(ai, cancer[0]) for ai, cancer in match(cases, out)]
    trios = match(cases, out, MATCHES)
    raw = [[(ai, cancer[0]) for ai, cancer in match(cases, drop)]
           for drop in ({c["doi"] for c in cases if c["doi"].startswith("10.1155/")}, set())]
    full, wide = ([(a, c) for a, c in pairs if a["doi"] in own and c["doi"] in own] for own in (matched, topical))
    require(pairs and full and wide, "没有可用配对")
    for a, c in pairs:
        require((a["published"], a["retracted"]) == (c["published"], c["retracted"]), "配对年份不一致")
    citers = {(r["doi"], r["retracted"]): {k: int(r[k]) for k in ("citers", "pubmed", "field_known", "tech")}
              for r in read("citers")}
    return cases, matched, topical, pairs, trios, raw, full, wide, citers


def citer_shares(group, matched, citers, count, base):
    """Share per paper: retracted cases, their controls, and the within-case difference."""
    rows = []
    for case in group:
        got = [citers.get((r["doi"], case["retracted"])) for r in (case, *matched[case["doi"]])]
        own, others = got[0], [g for g in got[1:] if g and g["citers"] >= MIN_CITERS and g[base]]
        if own and own["citers"] >= MIN_CITERS and own[base] and others:
            x, y = own[count] / own[base], mean(g[count] / g[base] for g in others)
            rows.append((x, y, x - y))
    return rows


def table():
    _, matched, topical, pairs, *_ = compute()
    stream = io.StringIO()
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(["published", "retracted", "group", "doi", "pair", "pre_total", "pre_rate", "retention",
                     "journal_controls", "journal_control_retention", "journal_relative",
                     "topic_controls", "topic_control_retention", "topic_relative"])
    for number, pair in enumerate(pairs, 1):
        for c in pair:
            line = [c["published"], c["retracted"], c["group"], c["doi"], number, pre(c)[0],
                    f"{pre(c)[1]:.3f}", f"{retention(c):.3f}"]
            for own in (matched.get(c["doi"], []), topical.get(c["doi"], [])):
                line += [len(own), f"{mean(retention(r) for r in own):.3f}" if own else "",
                         f"{math.exp(relative(c, own)):.3f}" if own else ""]
            writer.writerow(line)
    return stream.getvalue()


def report():
    cases, matched, topical, pairs, trios, raw, full, wide, citers = compute()
    pct = {"digits": 1, "scale": 100}

    def gap(items, last=LAST):
        return [retention(a, last) - retention(c, last) for a, c in items]

    def adjusted(items, own, last=LAST):
        return [relative(a, own[a["doi"]], last) - relative(c, own[c["doi"]], last) for a, c in items]

    def additive(items, own):
        def one(c):
            return retention(c) - mean(retention(r) for r in own[c["doi"]])
        return [one(a) - one(c) for a, c in items]

    first = gap(pairs)
    groups = {label: [p[i] for p in pairs if p[i]["doi"] in matched] for i, label in enumerate(("生物医学 AI", "肿瘤"))}
    lines = [
        "# H002 复算结果", "",
        "由 [analyze.py](../analyze.py) 离线生成，规则见 [protocol.md](../protocol.md)。"
        "括号内为 10,000 次重抽样的 95% 区间。", "",
        "## 样本", "",
        "| 步骤 | 生物医学 AI | 肿瘤 |", "| --- | ---: | ---: |",
    ]
    out = exclusions(cases)
    for label, keep in (("两组共有年份层中的非重叠候选", lambda c: True),
                        ("撤稿前至少 5 引", lambda c: pre(c)[0] >= MIN_PRE),
                        ("再剔除误分题目和 Hindawi DOI", lambda c: pre(c)[0] >= MIN_PRE and c["doi"] not in out)):
        lines.append(f"| {label} | " + " | ".join(
            str(sum(keep(c) for c in cases if c["group"] == g)) for g in ("ai", "cancer")) + " |")
    lines += [f"| 一对一配对 | {len(pairs)} | {len(pairs)} |",
              f"| 两篇都有同刊对照的配对 | {len(full)} | {len(full)} |",
              f"| 两篇都有同主题对照的配对 | {len(wide)} | {len(wide)} |", "",
              "## 1　配对后的留存比差距", "",
              "| 口径 | 配对数 | AI 减肿瘤，中位数 | AI 较高 / 较低 / 持平 |", "| --- | ---: | ---: | ---: |"]
    for label, values in (("**主分析，算到 2025 年**", first), ("算到 2026 年", gap(pairs, 2026)),
                          ("一篇 AI 对至多三篇肿瘤", [retention(a) - mean(retention(c) for c in cs) for a, cs in trios]),
                          ("只排除 Hindawi，保留误分题目", gap(raw[0])),
                          ("误分题目和漏标的 Hindawi 都保留", gap(raw[1]))):
        lines.append(f"| {label} | {len(values)} | {show(values)} | {sum(v > 0 for v in values)} / "
                     f"{sum(v < 0 for v in values)} / {sum(v == 0 for v in values)} |")
    lines += ["", "## 2　与未撤稿对照相比", "",
              "| 对照与组别 | 论文数 | 撤稿论文留存比 | 对照留存比 | 相对留存 Q | Q 小于 1 的篇数 | 撤稿前末年与窗口均值之比的差 |",
              "| --- | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for kind, items, own in (("同刊", full, matched), ("同主题", wide, topical)):
        for label, group in (("生物医学 AI", [a for a, _ in items]), ("肿瘤", [c for _, c in items])):
            logs = [relative(c, own[c["doi"]]) for c in group]
            early = [trend(c, own[c["doi"]]) for c in group if int(c["retracted"]) - int(c["published"]) > 2]
            lines.append(f"| {kind}，{label} | {len(group)} | {median(retention(c) for c in group):.2f} | "
                         f"{median(mean(retention(r) for r in own[c['doi']]) for c in group):.2f} | "
                         f"{show(logs, transform=math.exp, sign=False)} | {sum(v < 0 for v in logs)} | "
                         f"{show(early)}，n = {len(early)} |")
    three = []
    for a, cancer in trios:
        rest = [relative(c, matched[c["doi"]]) for c in cancer if c["doi"] in matched]
        if a["doi"] in matched and rest:
            three.append(relative(a, matched[a["doi"]]) - mean(rest))
    lines += ["", "| AI 的 Q 除以肿瘤的 Q | 配对数 | 中位数 | AI 较高 / 较低 |", "| --- | ---: | ---: | ---: |"]
    for label, values in (("**主分析，同刊对照，算到 2025 年**", adjusted(full, matched)),
                          ("同刊对照，算到 2026 年", adjusted(full, matched, 2026)),
                          ("同刊对照，一篇 AI 对至多三篇肿瘤", three),
                          ("同主题对照，算到 2025 年", adjusted(wide, topical)),
                          ("同主题对照，算到 2026 年", adjusted(wide, topical, 2026))):
        lines.append(f"| {label} | {len(values)} | {show(values, transform=math.exp, sign=False)} | "
                     f"{sum(v > 0 for v in values)} / {sum(v < 0 for v in values)} |")
    lines += ["", "| 差值口径，撤稿论文 R 减对照 R，再取 AI 减肿瘤 | 配对数 | 中位数 | AI 较高 / 较低 |",
              "| --- | ---: | ---: | ---: |"]
    for label, values in (("同刊对照", additive(full, matched)), ("同主题对照", additive(wide, topical))):
        lines.append(f"| {label} | {len(values)} | {show(values)} | "
                     f"{sum(v > 0 for v in values)} / {sum(v < 0 for v in values)} |")
    lines += ["",
              "## 3　施引文献的去向", "",
              "占比先按论文计算，再取中位数。对照值为每篇撤稿论文各同刊对照的均值。"
              "这里比较论文与自身对照，不要求配对的另一篇也有对照。", "",
              "| 组别与指标 | 论文数 | 撤稿论文 | 未撤稿对照 | 差值（百分点） |", "| --- | ---: | ---: | ---: | ---: |"]
    for label, group in groups.items():
        for metric, count, base in (("PubMed 收录", "pubmed", "citers"), ("计算机、工程、数学与决策科学", "tech", "field_known")):
            rows = citer_shares(group, matched, citers, count, base)
            if rows:
                lines.append(f"| {label}，{metric} | {len(rows)} | {100 * median(r[0] for r in rows):.1f}% | "
                             f"{100 * median(r[1] for r in rows):.1f}% | {show([r[2] for r in rows], **pct)} |")
    lines += ["", "## 4　看过结果后增加的检查", "",
              "以下各项在主结果算出后才决定，用来判断结论靠哪些论文支撑，没有校正多重比较。", "",
              "| 检查 | 第 1 问，R 之差 | 第 2 问，同刊 Q 之比 | 第 2 问，同主题 Q 之比 |", "| --- | ---: | ---: | ---: |"]
    ratio = {"transform": math.exp, "sign": False}
    both = {a["doi"] for a, _ in full} & {a["doi"] for a, _ in wide}
    for label, keep in (("主结果", lambda a, c: True),
                        (f"去掉 {JAIHC}", lambda a, c: a["journal"] != JAIHC),
                        ("去掉 2022 年的撤稿", lambda a, c: a["retracted"] != "2022"),
                        ("两篇撤稿前都至少 10 引", lambda a, c: min(pre(a)[0], pre(c)[0]) >= 10),
                        ("只看两套对照都有的配对", lambda a, c: a["doi"] in both)):
        kept = [[p for p in items if keep(*p)] for items in (pairs, full, wide)]
        lines.append(f"| {label} | {show(gap(kept[0]))}，n = {len(kept[0])} | "
                     f"{show(adjusted(kept[1], matched), **ratio)}，n = {len(kept[1])} | "
                     f"{show(adjusted(kept[2], topical), **ratio)}，n = {len(kept[2])} |")
    results = (pairs, gap(pairs)), (full, adjusted(full, matched)), (wide, adjusted(wide, topical))
    lines.append("| 按 AI 论文的期刊整组重抽样 | " + " | ".join(
        show(v, found=by_journal(items, v), **({} if i == 0 else ratio)) for i, (items, v) in enumerate(results)) + " |")
    lines.append("| 符号检验 p 值 | " + " | ".join(f"{sign_test(v):.3f}" for _, v in results) + " |")
    lines += ["", "另比较两组未撤稿对照。下表为 AI 对照的留存比除以肿瘤对照的留存比，后窗口总引文各加 0.5。", "",
              "| 对照 | 配对数 | 中位数 |", "| --- | ---: | ---: |"]
    for label, items, own in (("同刊", full, matched), ("同主题", wide, topical)):
        values = [math.log(mean(retention(r, add=0.5) for r in own[a["doi"]]))
                  - math.log(mean(retention(r, add=0.5) for r in own[c["doi"]])) for a, c in items]
        lines.append(f"| {label} | {len(values)} | {show(values, **ratio)} |")
    slots = [r["doi"] for a, _ in full for r in matched[a["doi"]]]
    lines += ["", f"同刊比较中，{len(full)} 篇 AI 论文共用到 {len(slots)} 个对照位置，只有 {len(set(slots))} 篇不同的论文。"
              f"其中 {sum(len(matched[a['doi']]) == 1 for a, _ in full)} 篇 AI 论文只有一个对照，"
              f"同一篇对照最多被用 {max(slots.count(d) for d in slots)} 次。"]
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="只比对，不写文件")
    args = parser.parse_args()
    for path, text in ((HERE / "results" / "report.md", report()), (HERE / "results" / "pairs.csv", table())):
        if args.check:
            require(path.read_text(encoding="utf-8") == text, f"{path.name} 与复算结果不同")
        else:
            path.parent.mkdir(exist_ok=True)
            path.write_text(text, encoding="utf-8", newline="\n")
    print("H002 核对通过" if args.check else "H002 结果已写入 results/")


if __name__ == "__main__":
    main()
