"""Recompute H011 from aggregate results. Optional verification uses local PMC files."""
import argparse
import csv
import hashlib
from decimal import Decimal
from fractions import Fraction
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
REPORT = HERE / "results" / "comparisons.md"
SOURCES = {
    "PMC11701072.1.xml": "7293e5568f30327e1fcabc41e0eb04541815993ef40bccf9974f51a706afd029",
    "41746_2024_1424_MOESM1_ESM.docx": "1bb22ebe1b445e1ecc4dff1532f6a276c0a6c6f0fc94a1a9ecfa74c8544c1156",
    "PMC7484266.1.xml": "e2588e10d867f2a36b1a010dbe0793dd6b141b90e200ff9467498f01a71fe710",
    "PMC8134945.1.xml": "af95e303131e96cc71025431d57b3a97336d2f2b207b13ff3c5c244930617f1a",
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(name):
    with (HERE / "data" / (name + ".csv")).open(encoding="utf-8-sig", newline="") as f:
        rows = csv.reader(f)
        next(rows)
        return list(rows)


def content(node):
    return " ".join("".join(node.itertext()).split())


def verify(folder, retina, mri, luad):
    for file, sha in SOURCES.items():
        require(hashlib.sha256((folder / file).read_bytes()).hexdigest() == sha, file)
    with ZipFile(folder / "41746_2024_1424_MOESM1_ESM.docx") as z:
        tables = ET.fromstring(z.read("word/document.xml")).findall(".//{*}tbl")
    t1, t2 = [[[content(c) for c in row.findall("{*}tc")] for row in t.findall("{*}tr")]
              for t in tables[:2]]
    prose = content(ET.parse(folder / "PMC11701072.1.xml").find("body"))
    for i, row in enumerate(retina):
        x, y, total = t1[3 + 3*i:6 + 3*i]
        col = 1 + 6*i  # The supplementary Word table has blank spacer columns.
        require([x[0], total[4], *x[2:4], *y[2:4], total[5], t2[-1][col]] == row[:8]
                and t2[4][col] == row[6] and t2[-1][0] == "6", "Lin 补表 1 或 2 不符")
        require(all(f"{acc} on {row[0]}" in prose for acc in row[8:]), "补图 5 正文不符")
    root = ET.parse(folder / "PMC7484266.1.xml")
    table = root.find(".//table-wrap[@id='T2']")
    values = {content(row[0]): [content(x) for x in row[1:]] for row in table.iter("tr")}
    methods = ["3D U-Net CNN", "3D U-Net CNN with data re-weighting",
               "3D U-Net with Iterative label cleaning"]
    require([values[k] for k in methods] == [r[1:] for r in mri], "Karimi 表 2 不符")
    body = content(ET.parse(folder / "PMC8134945.1.xml").find("body"))
    n, pairs, cross, proteins, before, after, shared, new, final = luad
    anchors = [f"used {n} tumor samples", "four pairs of swapping samples",
               "two swaps involved samples with different genders", f"{proteins:,} proteins",
               f"only {before} DEPS", f"{after} DEPs were identified", f"{shared} were identified",
               f"{new} were identified only", f"{final:,} DEPs were identified"]
    require((pairs, cross) == (4, 2) and all(s in body for s in anchors), "Yoo 正文不符")


def compatible(n, printed):
    """Integer k with printed-.0005 <= k/n < printed+.0005, rounded half up."""
    a = Decimal(printed)
    require(n > 0 and 0 <= a <= 1 and a.as_tuple().exponent == -3, printed)
    v = int(a * 1000)
    lo = max(0, (n * (2*v-1) + 1999) // 2000)
    hi = min(n, (n * (2*v+1) - 1) // 2000)
    require(lo <= hi, f"找不到相容计数 {printed}, N={n}")
    return lo, hi


def deletion_bounds(n, old, lo, hi):
    """Binary endpoints only. Delete exactly those whose final label changed."""
    require(n/2 < old < lo <= hi <= n, "本推导要求初始多数一致且改标有净增益")
    # For a fixed final count c, f originally correct labels become wrong.
    # B retains old-f matches among n-(c-old)-2*f records. The ratio increases
    # with f since old+c>n. At f=n-c it reaches one. No records are simulated.
    return Fraction(old, n - (lo-old)), Fraction(1)


def result(retina, mri, luad):
    require([r[0] for r in retina] == ["EyePACS", "APTOS-2019"], "核查影像队列")
    lines = [
        "# H011 公开数字能回答到哪一步", "",
        "[研究解释](../README.md) · [数据来源与定义](../data/README.md)", "",
        "## 多人复核与自动改标的一致数", "",
        "同一行以同一批影像为分母。变动均相对原标签，负数表示净损失。", "",
        "| 数据 | 原一致数 / 全部 | 方法 | 报告一致率 | 相容的一致数 | 一致数净变化 |",
        "| --- | ---: | --- | ---: | ---: | ---: |",
    ]
    bounds = []
    for name, n, x, y, z, w, initial, *rates in retina:
        n, x, y, z, w = map(int, (n, x, y, z, w))
        old = x + w
        a, b = compatible(n, initial)
        require(len(rates) == 3 and x+y+z+w == n and min(x,y,z,w) >= 0 and a <= old <= b, name)
        for method, rate in zip(("Cleanlab 六轮", "Docta 六轮", "Fastdup 平台期"), rates):
            lo, hi = compatible(n, rate)
            lines.append(f"| {name} | {old:,} / {n:,} | {method} | {rate} | "
                         f"{lo:,} 至 {hi:,} | {lo-old:+,} 至 {hi-old:+,} |")
        lo, hi = compatible(n, rates[0])
        low, high = deletion_bounds(n, old, lo, hi)
        bounds.append(f"| {name} | ≥ {lo-old} | {float(low):.2%} 至 {float(high):.2%} | "
                      f"{lo/n:.2%} 至 {hi/n:.2%} |")
    lines.extend([
        "", "## 如果删掉所有最终改标的影像", "",
        "只讨论 Cleanlab 六轮。以下是二分类和固定分母假设下的数学界限，论文没有运行该删除组。", "",
        "| 数据 | 改标组比删除组至少多保留的一致标签数 | 删除后可能的一致率 | 改标后相容的一致率 |",
        "| --- | ---: | ---: | ---: |", *bounds, "",
        "三位小数四舍五入产生计数范围。删除组另受改对和改错各自数量未知的影响。两种范围均非置信区间。",
        "", "## 同一脑部影像任务的三种处理", "",
        "| 训练处理 | Dice | 病灶计数 F1 |", "| --- | ---: | ---: |",
    ])
    require([r[0] for r in mri] == ["original", "skip", "repair"], "核查 MRI 比较组")
    vals = []
    for label, (_, dsc, f1) in zip(("原标注", "动态跳过", "补标"), mri):
        vals.append((Decimal(dsc), Decimal(f1)))
        require(all(0 <= x <= 1 for x in vals[-1]), label)
        lines.append(f"| {label} | {dsc} | {f1} |")
    for j, label in enumerate(("原标注", "动态跳过")):
        lines.append(f"| 补标减{label} | {vals[2][0]-vals[j][0]:+.3f} | {vals[2][1]-vals[j][1]:+.3f} |")
    n, pairs, cross, proteins, before, after, shared, new, final = luad
    require(0 < cross <= pairs and 2*pairs < n and 0 < before <= proteins
            and 0 < after <= proteins and 0 < shared <= shared+new == final <= proteins, "核查 LUAD")
    lines.extend([
        "", "## 同一队列的两项差异分析", "",
        f"共 {n} 例，{pairs} 对互换，涉及 {pairs*2} 例（{pairs*2/n:.2%}）。"
        f"若只删这批错配，剩 {n-2*pairs} 例。若逐对改回且无其他剔除，保留 {n} 例。", "",
        f"性别分组受 {cross} 对互换影响。{proteins:,} 项蛋白中，达到 FDR < 5% 的数量"
        f"从 {before} 增至 {after}，净增 {after-before} 项，为原数的 {after/before:.2f} 倍。", "",
        f"免疫分组纠正后共 {final:,} 项，其中处理前后共有 {shared} 项，"
        f"纠正后独有 {new} 项（{new/final:.2%}）。独有量不能直接当净增量。", "",
        "两项均无同一批错配删除后的关联结果。显著项计数没有外部复核分母。", "",
    ])
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--source", type=Path)
    args = parser.parse_args()
    retina, mri = read("retina"), read("mri")
    row, = read("luad")
    luad = list(map(int, row))
    if args.source:
        verify(args.source, retina, mri, luad)
    output = result(retina, mri, luad)
    if args.check:
        require(REPORT.read_text(encoding="utf-8") == output, "H011 结果尚未更新")
    else:
        REPORT.parent.mkdir(exist_ok=True)
        REPORT.write_text(output, encoding="utf-8")
    print("H011 OK", "including PMC source checks" if args.source else "offline")


if __name__ == "__main__":
    main()
