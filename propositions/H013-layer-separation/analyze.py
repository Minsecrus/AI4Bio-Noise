"""Recompute the H013 layer table offline from data/ladders.csv. Rules are in protocol.md.

Values may be plain numbers, ranges like 0.36-0.45, or bounds like >0.9 and <0.20; an
annotation in brackets after the number is kept in the table but ignored in arithmetic.
Every derived quantity is an interval, and conclusions use its conservative end.
"""
import argparse
import csv
import re
from collections import defaultdict
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROLES = ("reported", "corrected", "ceiling", "more_data", "reference")
SUBFIELDS = ("protein", "single_cell", "preclinical", "drug")
NUMBER = r"[+\u2212-]?\d+(?:\.\d+)?"
FORM = re.compile(rf"^(?P<rel>[<>\u2248]|约)?\s*(?P<a>{NUMBER})(?:\s*[-\u2013~]\s*(?P<b>{NUMBER}))?\s*(?:[（(].*)?$")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def parse_value(text):
    """Return the value as a closed interval (low, high); None marks an open end."""
    m = FORM.match(text.strip())
    require(m, f"无法解析数值 {text!r}")
    a = Decimal(m["a"].replace("\u2212", "-"))
    if m["b"]:
        b = Decimal(m["b"].replace("\u2212", "-"))
        require(m["rel"] is None and a <= b, f"区间不合法 {text!r}")
        return a, b
    if m["rel"] == ">":
        return a, None
    if m["rel"] == "<":
        return None, a
    return a, a


def read():
    with (HERE / "data" / "ladders.csv").open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    require(rows, "ladders.csv 为空")
    for i, r in enumerate(rows, 2):
        require(r["subfield"] in SUBFIELDS, f"第 {i} 行 subfield 不在词表中")
        require(r["role"] in ROLES, f"第 {i} 行 role 不在词表中")
        require(r["better"] in ("higher", "lower", ""), f"第 {i} 行 better 不合法")
        require(r["level"] in ("A", "B", "C", ""), f"第 {i} 行 level 不合法")
        require(r["doi"] and r["location"], f"第 {i} 行缺来源或定位")
        require((r["better"] == "") == (r["perfect"] == ""), f"第 {i} 行 better 与 perfect 须同时填或同时空")
        parse_value(r["value"])
        if r["perfect"]:
            Decimal(r["perfect"])
    return rows


def distance(row):
    """Distance from the perfect value as an interval (low, high); None marks an unbounded end."""
    lo, hi = parse_value(row["value"])
    perfect = Decimal(row["perfect"])
    if row["better"] == "higher":
        near, far = hi, lo
    else:
        near, far = lo, hi
    d_lo = abs(perfect - near) if near is not None else Decimal(0)
    d_hi = abs(perfect - far) if far is not None else None
    return d_lo, d_hi


def minus(a, b):
    """Interval difference a - b: (a_lo - b_hi, a_hi - b_lo)."""
    lo = None if a[0] is None or b[1] is None else a[0] - b[1]
    hi = None if a[1] is None or b[0] is None else a[1] - b[0]
    return lo, hi


NO_FALLBACK = {"single_cell-2", "single_cell-11"}


def comparable(a, b):
    """Necessary metadata checks, in addition to the manual same-sample classification."""
    fields = ("doi", "task", "dataset", "metric", "better", "perfect", "n", "n_unit")
    return a["level"] == b["level"] == "A" and all(a[k] and a[k] == b[k] for k in fields)


def comparisons(name, group):
    """Pair corrected with reported rows of the same method; compare each against the ceilings.

    A ladder with reported rows but no corrected ones (for example a blind test) compares the
    reported value itself against the ceilings, marked compare_role = reported.
    Ladders in NO_FALLBACK are suppressed from fallback (uncorrected reported values).
    """
    sample = next(r for rs in group.values() for r in rs)
    if not sample["perfect"]:
        return {"ladder_id": name, "directional": True}
    reported = group.get("reported", [])
    out = {"ladder_id": name, "rows": []}
    corrected_base = [("corrected", r) for r in group.get("corrected", [])]
    if corrected_base:
        base = corrected_base
    elif name not in NO_FALLBACK:
        base = [("reported", r) for r in reported] or [(None, None)]
    else:
        base = [(None, None)]
    for compare_role, row in base:
        entry = {"compare_role": compare_role, "row": row}
        if compare_role == "corrected":
            pair = [p for p in reported if p["method"] == row["method"] and p["level"] == "A"]
            if len(pair) == 1 and comparable(row, pair[0]):
                entry["inflation"] = minus(distance(row), distance(pair[0]))
        entry["ceilings"] = []
        for c in group.get("ceiling", []):
            if c["level"] == "C":
                continue
            limit = {"condition": c["condition"], "level": c["level"], "measurement_limit": distance(c)}
            if row is not None and c["level"] in ("A", "B") and row["level"] in ("A", "B"):
                gap = minus(distance(row), distance(c))
                limit["remaining_gap"] = gap
                limit["at_limit"] = ("certain" if gap[1] is not None and gap[1] <= 0
                                     else "possible" if gap[0] is None or gap[0] <= 0 else "no")
                if not comparable(row, c):
                    if limit["at_limit"] == "certain":
                        limit["at_limit"] = "possible"
                    limit["parallel"] = True
                inflation = entry.get("inflation")
                if (not limit.get("parallel") and c["level"] == "A" and inflation and limit["at_limit"] == "no"
                        and inflation[0] is not None and inflation[0] >= 0 and gap[1] is not None):
                    limit["masked_share_min"] = inflation[0] / gap[1]
            entry["ceilings"].append(limit)
        out["rows"].append(entry)
    return out


def fmt(x):
    if isinstance(x, tuple):
        lo = fmt(x[0]) if x[0] is not None else "?"
        hi = fmt(x[1]) if x[1] is not None else "?"
        return lo if lo == hi else f"{lo} 至 {hi}"
    return f"{x:.4f}".rstrip("0").rstrip(".") if isinstance(x, Decimal) else str(x)


def coverage(grouped):
    """Count distinct ladders, not comparisons, papers or independent replications."""
    counts = defaultdict(set)
    for name, group in grouped.items():
        counts["total"].add(name)
        if all(group.get(role) for role in ("reported", "corrected", "ceiling", "more_data")):
            counts["four"].add(name)
        for entry in comparisons(name, group).get("rows", []):
            if "inflation" in entry:
                counts["paired"].add(name)
            for c in entry["ceilings"]:
                if "remaining_gap" in c:
                    counts["parallel" if c.get("parallel") else "direct"].add(name)
                if "masked_share_min" in c:
                    counts["share"].add(name)
    return counts


def report():
    rows = read()
    grouped = defaultdict(lambda: defaultdict(list))
    for r in rows:
        grouped[r["ladder_id"]][r["role"]].append(r)
    counts = coverage(grouped)
    lines = ["# H013 · 同一指标能比较到哪一步", "",
             "由 [分析脚本](../analyze.py) 根据[合并表](../data/ladders.csv)生成。见[判定规则](../protocol.md)。", "",
             f"共 {len(rows)} 行、{len(grouped)} 条阶梯。分母按阶梯去重，每条阶梯可含多种方法。同一论文或同一对数值可能复用。", "",
             "| 检查 | 阶梯数 | 编号 |", "| --- | ---: | --- |"]
    for label, key in [("四种角色均有登记，暂不论可比性", "four"),
                       ("可作同方法、同指标 A 级评估差", "paired"),
                       ("可与重复读数并列，但样本或论文不同", "parallel"),
                       ("有同口径的 A 级模型与重复读数比较", "direct"),
                       ("可按原规则计算遮蔽份额下限", "share")]:
        lines.append(f"| {label} | {len(counts[key])} | {', '.join(sorted(counts[key])) or '—'} |")
    lines += ["", "## 同方法对照与重复测量", "",
              "评估差为校正后到理想值的距离减去校正前距离，正值表示校正后表现下降。它也可能包括训练样本量或分布变化。"
              "重复读数只作参照，不能直接当作预测极限。空格以破折号表示，不能按零处理。", "",
              "| 阶梯 | 指标 | 方法 | 报告值 | 校正值 | 评估差 | 重复测量参考 | A 级差距 | 遮蔽份额下限 |",
              "| --- | --- | --- | ---: | ---: | ---: | --- | ---: | ---: |"]
    refs, missing = [], []
    for name, group in sorted(grouped.items()):
        keys = {(r["metric"], r["better"], r["perfect"], r["subfield"]) for rs in group.values() for r in rs}
        require(len(keys) == 1, f"阶梯 {name} 的指标、方向或完美值不一致")
        for ref in group.get("reference", []):
            refs.append(f'| {name} | {ref["value"]} | {ref["condition"]} | {ref["note"]} |')
        shown = False
        for entry in comparisons(name, group).get("rows", []):
            row = entry["row"]
            if not row:
                continue
            matched = "inflation" in entry
            if not matched and not any("remaining_gap" in c for c in entry["ceilings"]):
                continue
            reported = row["value"] if entry["compare_role"] == "reported" else "—"
            corrected = row["value"] if entry["compare_role"] == "corrected" else "—"
            if matched:
                reported = next(p["value"] for p in group["reported"]
                                if p["method"] == row["method"] and p["level"] == "A")
            for c in entry["ceilings"] or [{}]:
                shown = True
                ref_text, gap, share = "—", "—", "—"
                if "remaining_gap" in c:
                    ref = next(q for q in group["ceiling"] if q["condition"] == c["condition"])
                    ref_text = f'{ref["value"]}（{ref["level"]}）{ref["condition"]}'
                    if not c.get("parallel"):
                        gap = fmt(c["remaining_gap"])
                if "masked_share_min" in c:
                    share = f'{100 * c["masked_share_min"]:.1f}%'
                lines.append(f'| {name} | {row["metric"]} | {row["method"]} | {reported} | {corrected} | '
                             f'{fmt(entry.get("inflation", "—"))} | {ref_text} | {gap} | {share} |')
        if not shown:
            missing.append(name)
    lines += ["", "protein-6 与 drug-1 中的 Pafnucy 为同一组数值。五项站点隔离分析也来自同一篇研究。", "",
              "## 估计量与非同口径参照", "", "以下各项单列，不参与上表的差距计算。", "",
              "| 阶梯 | 数值 | 定义 | 适用范围 |", "| --- | ---: | --- | --- |", *refs,
              "", "## 尚不能进入主比较的阶梯", "", "、".join(missing) + "。", "",
              "可逐条查看[数据表](../data/ladders.csv)中的判据、方法、样本量与出处。改变成功定义、切换汇总方式、"
              "只有重复测量、只有加数据结果或没有方向的效应量，均不能单独支持归因。", ""]
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="只比对，不写文件")
    args = parser.parse_args()
    path = HERE / "results" / "layers.md"
    text = report()
    if args.check:
        require(path.read_text(encoding="utf-8") == text, "layers.md 与复算结果不同")
        print("H013 核对通过")
    else:
        path.parent.mkdir(exist_ok=True)
        path.write_text(text, encoding="utf-8", newline="\n")
        print("H013 结果已写入 results/layers.md")


if __name__ == "__main__":
    main()
