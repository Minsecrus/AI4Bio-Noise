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
ROLES = ("reported", "corrected", "ceiling", "more_data")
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
            if len(pair) == 1 and row["level"] == "A":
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
                if c["level"] == "B" or row["level"] == "B":
                    if limit["at_limit"] == "certain":
                        limit["at_limit"] = "possible"
                    limit["parallel"] = True
                inflation = entry.get("inflation")
                if (c["level"] == "A" and inflation and limit["at_limit"] == "no"
                        and inflation[0] is not None and gap[1] is not None):
                    limit["masked_share_min"] = inflation[0] / gap[1]
            entry["ceilings"].append(limit)
        out["rows"].append(entry)
    return out


def fmt(x):
    if isinstance(x, tuple):
        lo = fmt(x[0]) if x[0] is not None else "?"
        hi = fmt(x[1]) if x[1] is not None else "?"
        return lo if lo == hi else f"{lo} 至 {hi}"
    return f"{x:.3f}".rstrip("0").rstrip(".") if isinstance(x, Decimal) else str(x)


def report():
    rows = read()
    grouped = defaultdict(lambda: defaultdict(list))
    for r in rows:
        grouped[r["ladder_id"]][r["role"]].append(r)
    lines = ["# H013 拆层表", "",
             "由 [analyze.py](../analyze.py) 离线生成，规则见 [protocol.md](../protocol.md)。",
             "差值的单位是各指标自身的单位，表示到完美值的距离之差；区间值按保守端解读。",
             "“比较行”为校正值；标 `(报告值)` 的阶梯没有校正行，直接以报告值对上限。", "",
             "| 阶梯 | 指标 | 方法与比较条件 | 人为水分 | 测量上限条件（级） | 测量限制 | 剩余差距 | 遮住份额下限 |",
             "| --- | --- | --- | ---: | --- | ---: | ---: | ---: |"]
    counts, directional = defaultdict(int), []
    for name in sorted(grouped):
        group = grouped[name]
        keys = {(r["metric"], r["better"], r["perfect"], r["subfield"]) for rs in group.values() for r in rs}
        require(len(keys) == 1, f"阶梯 {name} 的指标、方向或完美值不一致")
        sample = next(r for rs in group.values() for r in rs)
        counts[sample["subfield"]] += 1
        got = comparisons(name, group)
        if got.get("directional"):
            directional.append(f"- **{name}**（{sample['subfield']}，{sample['metric']}）：无方向与完美值，只作方向性记录，见数据表各行注释。")
            continue
        label = f"{name}<br>({sample['subfield']})"
        for entry in got["rows"]:
            row = entry["row"]
            if row is None:
                who = "（无可比较行）"
            else:
                tag = "（报告值）" if entry["compare_role"] == "reported" else ""
                who = f"{row['method'][:30]}{tag}：{row['condition'][:36]}"
            inflation = fmt(entry["inflation"]) if "inflation" in entry else "—"
            if not entry["ceilings"]:
                lines.append(f"| {label} | {sample['metric'][:24]} | {who} | {inflation} | 未找到 | — | — | — |")
            for c in entry["ceilings"]:
                gap = c.get("remaining_gap")
                parallel_tag = "仅平行读数，" if c.get("parallel") else ""
                gap_text = ("—" if gap is None else "已到测量上限" if c["at_limit"] == "certain"
                            else f"{fmt(gap)}（{parallel_tag}可能已到上限）" if c["at_limit"] == "possible"
                            else f"{fmt(gap)}{'（仅平行读数）' if c.get('parallel') else ''}")
                share = f"{100 * c['masked_share_min']:.0f}%" if "masked_share_min" in c else "—"
                lines.append(f"| {label} | {sample['metric'][:24]} | {who} | {inflation} "
                             f"| {c['condition'][:40]}（{c['level']}） | {fmt(c['measurement_limit'])} "
                             f"| {gap_text} | {share} |")
    lines += ["", "每个子领域的阶梯数：" + "，".join(f"{k} {counts.get(k, 0)}" for k in SUBFIELDS) + "。"]
    if directional:
        lines += ["", "## 方向性记录", ""] + directional
    return "\n".join(lines) + "\n"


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
