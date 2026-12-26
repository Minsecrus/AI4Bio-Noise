"""Recompute H010 from published aggregate counts, with optional local XML checks."""
import argparse
import csv
import hashlib
import re
from decimal import Decimal
from pathlib import Path
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent
REPORT = HERE / "results" / "counts.md"
XML = {
    "bachler": "c204bcff619112cde20fbf5ae93106d4703e2188f052f5ea82eb09024148a7e3",
    "drams": "0c3a724c8bcd41705c4d5b3e56238a370ccef3c19f63e9f33dc08f25f783c853",
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(name):
    with (HERE / "data" / (name + ".csv")).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.reader(f))[1:]


def get_xml(folder, key):
    data = (folder / (key + ".xml")).read_bytes()
    require(hashlib.sha256(data).hexdigest() == XML[key], f"{key} XML 版本不同")
    return ET.fromstring(data)


def table(root, number):
    tab = root.findall(".//body//table-wrap")[number - 1]
    return [[" ".join(" ".join(cell.itertext()).split()) for cell in row]
            for row in tab.iter("tr")]


def verify(folder, review, overlap, associations):
    # These selectors refer to the two fixed PMC XML releases, not arbitrary PDFs.
    study = get_xml(folder, "bachler")
    paragraph = next("".join(p.itertext()) for p in study.findall(".//body//p")
                     if "".join(p.itertext()).startswith("From our manual inspection"))
    main = re.findall(r"\d+", paragraph.split("The occurrence")[0].replace("Fig.\xa01A", ""))
    require(main == review[0][2:5], "Bachler 第 3 页复核分类不同")
    count, yes, agree, disagree = [r[1] for r in table(study, 1)[1:]]
    require([count, yes, agree] == [review[1][i] for i in (1, 2, 5)] and
            int(agree) + int(disagree) == int(yes) and review[1][3] == "0",
            "Bachler 表 1 计数不同")
    t = table(study, 2)
    extracted = [[code, *(row[i].split()[0] for row in t[2:])]
                 for i, code in enumerate(t[1], 1)]
    require(extracted == overlap, "Bachler 表 2 分列计数不同")
    for i, row in enumerate(t[2:], 1):
        require(int(row[-1].split()[0]) == sum(int(x[i]) for x in overlap),
                "Bachler 表 2 合计不同")
    t = table(get_xml(folder, "drams"), 2)
    extracted = []
    for sample, first, second in zip(t[1:-2:3], t[2:-2:3], t[3:-2:3]):
        for row in (first, second):
            threshold = re.search(r"<([0-9.]+)", row[0])[1]
            cols = [s.replace(",", "") for s in row[1:]]
            # A dash denotes an unreported comparison, never a zero.
            pairs = [s.rstrip(")").split(" (") if s != "-" else ["", ""] for s in cols[3:]]
            extracted.append([sample[0], threshold, *sample[2:4], *cols[:2],
                              *[v for pair in zip(*pairs) for v in pair]])
    require(extracted == associations, "Jiang 表 2 的分组或计数不同")


def report(review, overlap, associations):
    require([r[0] for r in review] == ["main_30", "carrot"], "复核范围不同")
    for key, n, yes, no, unclear, _ in review:
        require(int(n) == int(yes) + int(no) + int(unclear), key)
    n, yes, no, unclear = map(int, review[0][1:5])
    agree, subset = int(review[1][5]), int(review[1][2])
    require(len(set(r[0] for r in overlap)) == len(overlap) == 12, "表 2 应有 12 列物种")
    for code, *counts in overlap:
        old, new, common, only = map(int, counts)
        require(0 <= common <= old and new == common + only and only >= 0, code)
    old, new, common, only = [sum(map(int, col)) for col in list(zip(*overlap))[1:]]
    lines = [
        "# H010 公开计数复算", "", "[研究问题与来源](../README.md) · [脚本](../analyze.py)", "",
        "## 一项研究中的三种分母", "",
        "| 问题 | 分子 / 分母 | 比例 |", "| --- | ---: | ---: |",
        f"| 30 个基因组的全部候选中，原作者复核支持错注释 | {yes} / {n} | {yes/n:.2%} |",
        f"| 复核支持原注释 | {no} / {n} | {no/n:.2%} |",
        f"| 复核未决 | {unclear} / {n} | {unclear/n:.2%} |",
        f"| 若只保留能判定的条目，支持错注释 | {yes} / {yes+no} | {yes/(yes+no):.2%} |",
        f"| 胡萝卜子集中，另一份注释与作者支持的纠错一致 | {agree} / {subset} | {agree/subset:.2%} |",
        f"| 另 12 个版本匹配的基因组，早先清单被再次找到 | {common} / {old} | {common/old:.2%} |",
        "", f"清单比较中，旧清单独有 {old-common} 项，交集 {common} 项，"
        f"新流程独有 {only} 项。新流程共列出 {new} 项，独有部分未全部验证。",
        "", "## 修正样本身份后，新增关联和消失关联在 GTEx 中的支持度", "",
        "仅用 1 号染色体。外部支持差取两组 π₁ 估计之差，未提供时留空。", "",
        "| 组合 | FDR 上限 | 样本数前→后 | 关联数前→后 | 新增 | 消失 | 新增 π₁ | 消失 π₁ | 差 |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    keys = {(r[0], r[1]) for r in associations}
    require(len(keys) == len(associations) == 8, "关联比较缺项或重复")
    for name, fdr, m, k, before, after, gained, lost, a, b in associations:
        diff = ""
        if any((gained, lost, a, b)):
            require(int(before)-int(lost) == int(after)-int(gained) >= 0, name)
            require(0 <= Decimal(a) <= 1 and 0 <= Decimal(b) <= 1, name)
            diff = f"{Decimal(a)-Decimal(b):+.3f}"
        lines.append(f"| {name} | {fdr} | {m}→{k} | {before}→{after} | "
                     f"{gained} | {lost} | {a} | {b} | {diff} |")
    lines += ["", "同一队列的两种平台和两个阈值相互关联。各行不能相加或当成独立重复。"]
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="含两个原文 XML 的本地目录")
    parser.add_argument("--check", action="store_true", help="只检查已有结果")
    args = parser.parse_args()
    inputs = [read(name) for name in ("review", "overlap", "associations")]
    if args.source:
        verify(args.source, *inputs)
        print("两份原文 XML 核对通过")
    output = report(*inputs)
    if args.check:
        require(REPORT.read_text(encoding="utf-8") == output, "请更新复算表")
        print("H010 复算表核对通过")
    else:
        REPORT.parent.mkdir(exist_ok=True)
        REPORT.write_text(output, encoding="utf-8")
