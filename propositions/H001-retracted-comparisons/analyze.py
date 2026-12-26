"""Recompute the effect of dropping one cited reference per table, offline."""

import argparse
import csv
import io
import json
from datetime import date
from decimal import Decimal
from pathlib import Path


BASE = Path(__file__).resolve().parent
CORPUS = BASE.parents[1] / "data/processed/citation_context_qualitative.json"
WHOLE = "整表"


def read_csv(name):
    with (BASE / "data" / name).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def validate(cases, scores):
    corpus = json.loads(CORPUS.read_text(encoding="utf-8"))
    pairs = {
        (r["citing_doi"], r["retracted_doi"], r["match_mode"])
        for r in corpus["records"]
        if r.get("human_verified_category") == "unwarned_comparison_table_or_benchmark"
    }
    selected = {(c["citing_doi"], c["target_doi"], c["match_mode"]) for c in cases}
    if pairs != selected or len(pairs) != len(cases) or not pairs:
        raise ValueError("命题样本与语境审计的人工分类不一致，请核查来源和版本")
    if len({c["case_id"] for c in cases}) != len(cases):
        raise ValueError("案例编号重复")
    for c in cases:
        if date.fromisoformat(c["retracted_on"]) >= date.fromisoformat(c["published_on"]):
            raise ValueError(f"{c['case_id']} 未满足撤稿早于施引论文发表")
        if c["decision"] not in {"compare", "overview", "incomplete", "tests"}:
            raise ValueError(f"{c['case_id']} 未知的纳入决定")
    included = {c["case_id"] for c in cases if c["decision"] == "compare"}
    if not included or {s["case_id"] for s in scores} != included:
        raise ValueError("可复算案例与分数表不对应")
    for cid in included:
        rows = [int(s["row"]) for s in scores if s["case_id"] == cid]
        if rows != list(range(1, len(rows) + 1)):
            raise ValueError(f"{cid} 表格行号缺漏、重复或乱序")
    for s in scores:
        if s["score_pct"] == "N/A" and s["ref_no"]:
            continue
        if not 0 <= Decimal(s["score_pct"]) <= 100:
            raise ValueError(f"分数超出百分数范围 {s}")


def compare(case, rows, scope=WHOLE):
    authors = [r for r in rows if not r["ref_no"]]
    refs = [r for r in rows if r["ref_no"] and r["score_pct"] != "N/A"]
    target = [r for r in refs if r["ref_no"] == case["ref_no"]]
    other = [r for r in refs if r["ref_no"] != case["ref_no"]]
    if not authors or len(target) != 1 or not other:
        raise ValueError(f"{case['case_id']} {scope} 缺少作者、唯一目标或其余对照")
    before = max(Decimal(r["score_pct"]) for r in refs)
    after = max(Decimal(r["score_pct"]) for r in other)
    for row in authors:
        own = Decimal(row["score_pct"])
        yield {
            "case_id": case["case_id"], "scope": scope, "author_row": row["row"],
            "group": row["group"], "score_pct": own, "target_ref": case["ref_no"],
            "target_pct": target[0]["score_pct"], "n_before": len(refs), "n_after": len(other),
            "max_before_pct": before, "max_after_pct": after,
            "gap_before_pp": own - before, "gap_after_pp": own - after,
            "relation_changed": own.compare(before) != own.compare(after),
        }


def analyze(cases, scores):
    for case in cases:
        if case["decision"] != "compare":
            continue
        rows = [r for r in scores if r["case_id"] == case["case_id"]]
        yield from compare(case, rows)
        # Post-hoc sensitivity only. Keep the same author row in both variations.
        if case["case_id"] == "C09":
            for label, names in [
                ("仅 Cleveland UCI", {"Cleveland UCI"}),
                ("合并 Cleveland 两种写法", {"Cleveland UCI", "Cleveland"}),
            ]:
                yield from compare(case, [r for r in rows if r["group"] in names], label)


def format_csv(results):
    out = io.StringIO()
    writer = csv.DictWriter(out, fieldnames=list(results[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(results)
    return "\ufeff" + out.getvalue()


def report(cases, results):
    main = [r for r in results if r["scope"] == WHOLE]
    total = len({r["case_id"] for r in main})
    changed = {r["case_id"] for r in main if r["relation_changed"]}
    best = {r["case_id"] for r in main if r["max_before_pct"] != r["max_after_pct"]}
    targets = len({c["target_doi"] for c in cases})
    lines = [
        "# H001 复算结果",
        "",
        f"{len(cases)} 篇施引论文涉及 {targets} 个原审计目标。{total} 张表可以复算，共 {len(main)} 行作者分数。",
        f"移除指定对照行后，**{total} 张表中有 {len(best)} 张的最高对照分数发生变化，"
        f"有 {len(changed)} 张改变了作者分数相对最高对照的高低关系。**",
        "",
        "只比较表上印出的数字。不同任务和数据集之间不能据此判定模型优劣。"
        "一张表中的多行作者结果只计一次。详见[判据和局限](../README.md)。",
    ]
    for whole, heading in [(True, "整表主分析"), (False, "C09 的分组敏感性分析（不计入主分析）")]:
        lines.extend([
            "", f"## {heading}", "",
            "| 案例 | 作者行或分组 | 作者分数 | 移除分数 | 最高对照（前 → 后） | 差值（前 → 后，百分点） | 高低关系改变 |",
            "| --- | --- | ---: | ---: | ---: | ---: | --- |",
        ])
        for r in results:
            if (r["scope"] == WHOLE) != whole:
                continue
            name = f"第 {r['author_row']} 行 · {r['group']}" if whole else r["scope"]
            label = "是" if r["relation_changed"] else "否"
            lines.append(
                f"| {r['case_id']} | {name} | {r['score_pct']}% | {r['target_pct']}% | "
                f"{r['max_before_pct']}% → {r['max_after_pct']}% | "
                f"{r['gap_before_pp']:+} → {r['gap_after_pp']:+} | {label} |"
            )
    lines.extend([
        "", "## 原文与纳入记录", "",
        "表号链接到原表或期刊页面，参考文献编号链接到对应撤稿通知。C02 和 C07 仅核对到仓库留存的引文片段和出版元数据。",
        "", "| 案例 | 施引原文 | 被引条目 | 处理 | 依据 |", "| --- | --- | --- | --- | --- |",
    ])
    labels = {"compare": "复算", "overview": "定性记录", "incomplete": "缺整表", "tests": "检验统计量"}
    for c in cases:
        lines.append(
            f"| {c['case_id']} | [表 {c['table']}]({c['source_url']}) | "
            f"[文献 {c['ref_no']}](https://doi.org/{c['notice_doi']}) | "
            f"{labels[c['decision']]} | {c['note']} |"
        )
    lines.extend([
        "", "[来源和日期](../data/cases.csv) · [逐行输入](../data/scores.csv) · "
        "[逐行结果](comparisons.csv) · [生成脚本](../analyze.py)", "",
    ])
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Check without writing results")
    args = parser.parse_args()
    cases, scores = read_csv("cases.csv"), read_csv("scores.csv")
    validate(cases, scores)
    results = list(analyze(cases, scores))
    outputs = {"comparisons.csv": format_csv(results), "report.md": report(cases, results)}
    for name, content in outputs.items():
        path = BASE / "results" / name
        if args.check:
            if not path.is_file() or path.read_text(encoding="utf-8") != content:
                raise SystemExit(f"缺失或需更新 {path}")
        else:
            path.parent.mkdir(exist_ok=True)
            path.write_text(content, encoding="utf-8", newline="\n")
    print(("核对通过" if args.check else "已生成结果") + f"  {len(cases)} 篇，{len(scores)} 行原表数据")


if __name__ == "__main__":
    main()
