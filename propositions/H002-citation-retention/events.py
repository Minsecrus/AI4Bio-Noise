"""Follow-up on H002. Match Retraction Watch flags, then audit the fixed pairs offline."""
import argparse
import csv
import hashlib
import io
import math
import runpy
from collections import defaultdict
from datetime import datetime, date
from pathlib import Path

HERE = Path(__file__).resolve().parent
H = runpy.run_path(str(HERE / "analyze.py"))
SNAPSHOT = "6e54809a30653c8a16e8317614ae3255c5aa3016aa41474ef87b1965e61b56b0"
SOURCE = HERE.parents[1] / "data/external/retraction_watch.csv"
FLAGS = HERE / "data/retraction_flags.csv"
FIELDS = ("doi", "date", "rogue_editor", "compromised_review")
require = H["require"]


def eligible(cases):
    drop = H["exclusions"](cases)
    return {r["doi"]: r for r in cases if r["doi"] not in drop and H["pre"](r)[0] >= H["MIN_PRE"]}


def extract(path, pool):
    with path.open("rb") as source:
        digest = hashlib.sha256()
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(chunk)
    require(digest.hexdigest() == SNAPSHOT, "底表版本变化，不能直接接入已保存的配对")
    found = {}
    with path.open(encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f):
            doi = row["OriginalPaperDOI"].strip().lower()
            if doi not in pool or row["RetractionNature"] != "Retraction":
                continue
            require(doi not in found, f"{doi} 有多份撤稿公告，需复核")
            day = datetime.strptime(row["RetractionDate"].split()[0], "%m/%d/%Y").date()
            labels = {s.strip() for s in row["Reason"].split(";")}
            found[doi] = (day.isoformat(), int("Rogue Editor" in labels), int("Compromised Peer Review" in labels))
    require(set(found) == set(pool), "底表未覆盖候选池")
    out = io.StringIO()
    wr = csv.writer(out, lineterminator="\n")
    wr.writerow(FIELDS)
    wr.writerows((doi, *found[doi]) for doi in sorted(found))
    return out.getvalue()


def decode(text, pool):
    reader = csv.DictReader(io.StringIO(text))
    require(reader.fieldnames == list(FIELDS), "标记表列名错误")
    out = {}
    for r in reader:
        doi = r["doi"]
        require(doi in pool and doi not in out, "标记表 DOI 重复或未入组")
        require(date.fromisoformat(r["date"]).year == int(pool[doi]["retracted"]), "撤稿年不一致")
        require(all(r[k] in ("0", "1") for k in FIELDS[2:]), "未知原因标记")
        out[doi] = r
    require(set(out) == set(pool), "原因标记表未覆盖候选池")
    return out


def max_pairs(edges):
    """Maximum cardinality without replacement, not a fitted outcome model."""
    owner = {}

    def assign(a, visited):
        for c in edges[a]:
            if c not in visited:
                visited.add(c)
                if c not in owner or assign(owner[c], visited):
                    owner[c] = a
                    return True
        return False

    for a in sorted(edges):
        assign(a, set())
    return len(owner)


def support(pool, flags, keys):
    groups = defaultdict(list)
    for doi, r in pool.items():
        key = (r["published"], r["retracted"], *(flags[doi][k] for k in keys))
        groups[key, r["group"]].append(doi)
    edges = {}
    for (key, group), docs in groups.items():
        if group == "ai":
            for a in docs:
                rate = H["pre"](pool[a])[1]
                edges[a] = [c for c in groups.get((key, "cancer"), [])
                            if 0.5 <= H["pre"](pool[c])[1] / rate <= 2.0]
    return sum(bool(c) for c in edges.values()), max_pairs(edges)


def report(pool, flags, pairs, journals, topics):
    def key(a):
        return a["journal"], a["retracted"]

    target = (H["JAIHC"], "2022")
    group = [(a, c) for a, c in pairs if key(a) == target]
    rest = [(a, c) for a, c in pairs if key(a) != target]
    dates = [flags[a["doi"]]["date"] for a, _ in group]
    tags = lambda x: tuple(flags[x["doi"]][k] for k in FIELDS[2:])
    dual = sum(tags(a) == ("1", "1") for a, _ in group)

    def delta(items, first=False):
        return [H["retention"](a, int(a["retracted"]) + 1 if first else 2025) -
                H["retention"](c, int(c["retracted"]) + 1 if first else 2025) for a, c in items]

    def relative(items, own):
        v = [H["relative"](a, own[a["doi"]]) - H["relative"](c, own[c["doi"]])
             for a, c in items if a["doi"] in own and c["doi"] in own]
        return f'{H["show"](v, transform=math.exp, sign=False)}，n={len(v)}' if v else "—"

    lines = ["# H002 · 期刊、年份和撤稿原因能分开吗？", "",
             "探索性复核。先看到单刊和单年剔除结果，再检查交集。这里的分组不是预先指定的独立事件。"
             "除共同支持检查外始终锁定[原配对](pairs.csv)。区间按配对重抽 10,000 次，未校正选组、"
             "期刊内相关或多重比较。不能用区间是否跨零判定两组效应不同。", "",
             f"**{target[0]}** 在 2022 年涉及 {len(group)} 对，AI 论文撤稿日期从 {min(dates)} 到 {max(dates)}。"
             f"其中 {dual} 篇同时标注问题编辑与同行评审受损。时间接近、标签相同不足以认定为同一次调查。", "",
             "| 保留配对 | 对数 | AI 较高 / 较低 / 持平 | 留存比差中位数及 95% 区间 | 统一只看撤稿后首个完整年 |",
             "| --- | ---: | ---: | ---: | ---: |"]
    for label, items in (("全部", pairs), ("仅该刊 2022 年组", group), ("仅去掉该组", rest),
                         ("其余同时有两项标记的 AI 论文", [(a,c) for a,c in rest if tags(a) == ("1","1")])):
        v = delta(items)
        lines.append(f'| {label} | {len(v)} | {sum(x>0 for x in v)} / {sum(x<0 for x in v)} / {sum(x==0 for x in v)} | '
                     f'{H["show"](v)} | {H["show"](delta(items, True))} |')
    lines += ["", "第一列结果沿用截至 2025 年的完整年窗口。首年分析缩短较早撤稿的随访，保留原撤稿前分母。", "",
              "| 相对留存 Q 的配对比值 | 同刊未撤稿对照 | 同主题未撤稿对照 |",
              "| --- | ---: | ---: |"]
    for label, items in (("全部", pairs), ("仅去掉该组", rest)):
        lines.append(f"| {label} | {relative(items, journals)} | {relative(items, topics)} |")
    lines += ["", "## 可以同时匹配撤稿原因吗？", "",
              "从全部符合条件的撤稿候选重新检查。两个标记来自底表同一列 Reason 的多选标签，未标不代表没有发生。", "",
              "| 标记组合 | AI 候选 | 肿瘤候选 | 进入原配对的肿瘤论文 |", "| --- | ---: | ---: | ---: |"]
    for code, name in [(("1","1"), "两者均有"), (("1","0"), "仅问题编辑"), (("0","1"), "仅同行评审受损"),
                       (("0","0"), "两者均未标")]:
        counts = [sum(r["group"] == g and tags(r) == code for r in pool.values()) for g in ("ai", "cancer")]
        lines.append(f"| {name} | {counts[0]} | {counts[1]} | {sum(tags(c) == code for _, c in pairs)} |")
    lines += ["", "固定发表年、撤稿年，另要求撤稿前年均引文在对方的 0.5 至 2 倍内。"
              "对可行边作最大二分匹配，给出不放回时能匹配的上界，未使用撤稿后引文选对。", "",
              "| 另需完全相同的标记 | 至少有一名候选的 AI 篇数 | 最多不重复配对数 |",
              "| --- | ---: | ---: |"]
    for label, keys in (("无", ()), ("问题编辑", FIELDS[2:3]), ("同行评审受损", FIELDS[3:]), ("两项", FIELDS[2:])):
        n, k = support(pool, flags, keys)
        lines.append(f"| {label} | {n} | {k} |")
    lines += ["", "没有共同支持的原因组合不能靠回归调整恢复可比性。仅剔除集中撤稿组也不能识别纯学科效应。", "",
              "## 逐一剔除所有 AI 期刊与撤稿年组合", "",
              "| AI 期刊 | 撤稿年 | 剔除对数 | 剩余留存比差中位数及 95% 区间 |",
              "| --- | ---: | ---: | ---: |"]
    for journal, year in sorted({key(a) for a, _ in pairs}):
        kept = [(a, c) for a, c in pairs if key(a) != (journal, year)]
        lines.append(f'| {journal} | {year} | {len(pairs)-len(kept)} | {H["show"](delta(kept))} |')
    lines += ["", "## 交集逐对核查", "", "| 配对号 | AI 论文 DOI | 公告日期 | AI 留存 | 肿瘤留存 |",
              "| ---: | --- | --- | ---: | ---: |"]
    for i, (a, c) in enumerate(pairs, 1):
        if key(a) == target:
            lines.append(f'| {i} | {a["doi"]} | {flags[a["doi"]]["date"]} | {H["retention"](a):.3f} | {H["retention"](c):.3f} |')
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--source", type=Path, help="可选，逐 DOI 核对本地原始底表")
    args = parser.parse_args()
    cases, journals, topics, pairs, *_ = H["compute"]()
    pool = eligible(cases)
    text = extract(args.source, pool) if args.source else FLAGS.read_text(encoding="utf-8")
    flags = decode(text, pool)
    results = report(pool, flags, pairs, journals, topics)
    for path, data in ((FLAGS, text), (HERE / "results/events.md", results)):
        if args.check:
            require(path.read_text(encoding="utf-8") == data, f"{path.name} 与复算不符")
        elif path != FLAGS or args.source:
            path.write_text(data, encoding="utf-8", newline="\n")
    print("H002 集中撤稿与共同支持核对通过" if args.check else "H002 集中撤稿结果已生成")


if __name__ == "__main__":
    main()
