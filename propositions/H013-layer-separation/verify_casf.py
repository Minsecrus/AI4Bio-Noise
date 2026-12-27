"""Rebuild CASF metrics from published XLSX files or check a local aggregate extract."""
import argparse
import csv
from hashlib import sha256
from io import StringIO
from math import isclose, sqrt
from pathlib import Path
from statistics import correlation, fmean
from xml.etree import ElementTree as ET
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
CSV = ROOT / "data/casf_runs.csv"
REPORT = ROOT / "results/casf.md"
FIELDS = "source row model config train run n r rmse subset_n subset_rmse".split()
HASHES = {
    3: "37bb79173c243b91e2b5c197d11cbff20558b3d390b5a08ec13fe19631c7b276",
    4: "6ef15aabea5492f228ecab830d9a4e072358e0561bbdd21ddb42516a9b36952f",
    6: "3f3ebf7de7e5b4ebb69e6ed55ce522c807d02331eb0f31e633d748b3c146b40c",
    9: "38e378b00e26ad192c3716b15593d8a536b43eedb93205661a453a5e86cf118b",
}
CONDITIONS = {"original": "原始", "overlap": "仅去训练测试重叠", "clean": "再去训练冗余"}
SPLITS = ("original", "clean")
MODELS = ("GEMS", "Pafnucy", "GenScore")
BENCHMARKS = {
    "Fig5": (285, 144, "AT AU AW BB BH"),
    "ED2": (195, 101, "BK BL BN BS BY"),
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def close(a, b, context):
    require(isclose(float(a), float(b), rel_tol=0, abs_tol=1e-9), f"{context}: {a} != {b}")


def worksheet(folder, number, name):
    """Read cached cell values from a pinned source workbook."""
    path = folder / f"42256_2025_1124_MOESM{number}_ESM.xlsx"
    require(sha256(path.read_bytes()).hexdigest() == HASHES[number], f"Source changed: {path}")
    with ZipFile(path) as book:
        strings = ["".join(t.itertext()) for t in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        sheets = ET.fromstring(book.read("xl/workbook.xml")).find("{*}sheets")
        index = [s.get("name") for s in sheets].index(name) + 1
        sheet = ET.fromstring(book.read(f"xl/worksheets/sheet{index}.xml"))
        data = {}
        for row in sheet.find("{*}sheetData"):
            cells = {}
            for cell in row:
                value = cell.findtext("{*}v")
                if value is not None:
                    col = cell.get("r").rstrip("0123456789")
                    cells[col] = strings[int(value)] if cell.get("t") == "s" else value
            if cells:
                data[int(row.get("r"))] = cells
        return data


def extract(folder):
    records = []

    def add(*values):
        records.append(dict(zip(FIELDS, map(str, values), strict=True)))

    def score(x):
        return f"{float(x):.3f}"

    fig3 = worksheet(folder, 3, "Figure 3ab")
    for condition, start in zip(SPLITS, (3, 9)):
        for i, model in enumerate(MODELS, start):
            row = fig3[i]
            require(row["B"].startswith(model), f"Fig3 row {i}")
            for cols, summary in (("HIJKL", "N"), ("VWXYZ", "AB")):
                close(fmean(float(row[c]) for c in cols), row[summary], f"Fig3 {summary}{i}")
            for run, (r, e) in enumerate(zip("HIJKL", "VWXYZ"), 1):
                add("Fig3", i, model, row["B"], condition, run, 285, score(row[r]), score(row[e]), "", "")

    raw = worksheet(folder, 9, "Sheet1")
    objects = [raw[i] for i in range(5, 290)]
    require(len({row["A"] for row in objects}) == 285, "Expected 285 unique CASF2016 complexes")
    for row in objects:
        close(fmean(float(row[k]) for k in "IJKLM"), row["N"], row["A"])
    y = [float(row["B"]) for row in objects]
    for col in "DEFGIJKLMN":
        x = [float(row[col]) for row in objects]
        r = correlation(y, x)
        e = sqrt(fmean((a - b) ** 2 for a, b in zip(y, x)))
        close(r, raw[290][col], f"{col}290")
        close(score(e), raw[291][col], f"{col}291")
        if col in "IJKLM":
            j = "IJKLM".index(col)
            close(score(r), fig3[4]["HIJKL"[j]], f"Pafnucy r {col}")
            close(score(e), fig3[4]["VWXYZ"[j]], f"Pafnucy RMSE {col}")
        else:
            model = "Pafnucy ensemble" if col == "N" else raw[3]["D" if col in "DE" else "F"]
            condition = "clean" if col in "EG" else "original"
            add("S9", f"{col}5:{col}289", model, "", condition, "pooled", 285, f"{r:.9f}", score(e), "", "")

    gems = worksheet(folder, 4, "GEMS Models")
    require(gems == worksheet(folder, 6, "GEMS Models"), "S4 and S6 GEMS sheets differ")
    for source, (n, m, columns) in BENCHMARKS.items():
        r, e, subset, full_mean, subset_mean = columns.split()
        for condition, start in zip(CONDITIONS, (30, 83, 69)):
            for field, summary in ((e, full_mean), (subset, subset_mean)):
                close(fmean(float(gems[i][field]) for i in range(start, start + 5)),
                      gems[start][summary], f"{source} {summary}{start}")
            for seed in range(5):
                row = gems[start + seed]
                close(row["C"], seed, f"{source} seed")
                add(source, start + seed, "GEMS", row["B"], condition, seed, n,
                    score(row[r]), score(row[e]), m, score(row[subset]))
    return records


def complement(row, delta=0):
    n, m = int(row["n"]), int(row["subset_n"])
    full = float(row["rmse"]) + delta
    subset = float(row["subset_rmse"]) - delta
    return sqrt((n * full ** 2 - m * subset ** 2) / (n - m))


def average(rows, field="rmse"):
    return fmean(float(row[field]) for row in rows)


def crossing(before, after, delta=0):
    """Mixing weight at which the mean squared errors over seeds coincide."""
    p = int(before[0]["subset_n"]) / int(before[0]["n"])

    def difference(key):
        return (fmean((float(row[key]) + delta) ** 2 for row in after)
                - fmean((float(row[key]) - delta) ** 2 for row in before))

    full, subset = difference("rmse"), difference("subset_rmse")
    require(subset < 0 < full, "Expected a reversal between the full and independent sets")
    other = (full - p * subset) / (1 - p)
    weight = other / (other - subset)
    close(weight * subset + (1 - weight) * other, 0, "MSE crossing")
    return p, subset, other, weight


def render(records):
    groups = {}
    for row in records:
        key = row["source"], row["model"], row["train"]
        groups.setdefault(key, []).append(row)
    require(len(records) == 65 and len(groups) == 17, "Unexpected number of records or groups")

    def group(source, model, condition):
        rows = groups[source, model, condition]
        expected = {"pooled"} if source == "S9" else set(map(str, range(1, 6) if source == "Fig3" else range(5)))
        require({r["run"] for r in rows} == expected and len(rows) == len(expected), "Missing or duplicate run")
        n, m = BENCHMARKS.get(source, (285, "", ""))[:2]
        require(all((r["n"], r["subset_n"]) == (str(n), str(m)) for r in rows), "Unexpected benchmark size")
        return rows

    lines = [
        "# CASF 的同口径比较与子集复算",
        "",
        "[原文核对和复算命令](../source_review.md) · [逐次指标](../data/casf_runs.csv)",
        "",
        "## CASF2016 全部 285 个复合物",
        "",
        "图 3a、b 给每次训练单独评分，再平均五次得分。表中变化量均为 CleanSplit 减原始，RMSE 越小越好，单位为 pK。",
        "",
        "| 方法 | 原始 Pearson r | 清理后 r | 原始 RMSE | 清理后 RMSE | RMSE 变化 |",
        "| --- | ---: | ---: | ---: | ---: | ---: |",
    ]
    for model in MODELS:
        a, b = [group("Fig3", model, t) for t in SPLITS]
        lines.append(f"| {model} | {average(a, 'r'):.4f} | {average(b, 'r'):.4f} | "
                     f"{average(a):.4f} | {average(b):.4f} | {average(b)-average(a):+.4f} |")
    ensemble = average(group("S9", "Pafnucy ensemble", "original"))
    pre, post = (average(group("Fig3", "Pafnucy", t)) for t in SPLITS)
    lines.extend([
        "",
        f"附件 9 中，Pafnucy 原始模型若先对同一对象的五个预测求均值，再计算 RMSE，得到 {ensemble:.3f}。"
        f"把这个数与清理后五个得分的平均值 {post:.4f} 相减，会把增量多算约 {pre-ensemble:.3f}。"
        f"同口径增量为 {post-pre:+.4f}。GenScore 使用论文的分数换算，GEMS 的配置编号随训练集改变。",
        "",
        "下面两个检索对照各有一组逐对象预测，直接按附件 9 复算。两行使用相同的 285 个对象。",
        "",
        "| 检索方式 | 原始 r | 清理后 r | 原始 RMSE | 清理后 RMSE |",
        "| --- | ---: | ---: | ---: | ---: |",
    ])
    for model in ("Top 5 Complexes", "Top 5 Ligands"):
        a, b = [group("S9", model, t) for t in SPLITS]
        lines.append(f"| {model} | {average(a, 'r'):.6f} | {average(b, 'r'):.6f} | "
                     f"{average(a):.3f} | {average(b):.3f} |")
    lines.extend([
        "",
        "## GEMS 的全体与子集",
        "",
        "图 5 和扩展数据图 2 使用五个随机种子下的交叉验证。每列均先算单次 RMSE 再取均值。"
        "论文将低相似子集称为 independent subset。其余对象的数值由平方误差恒等式推算。",
        "",
        "| 测试集 | 训练集 | 全体 RMSE (N) | 低相似子集 (M) | 其余对象 (N−M) | 其余对象舍入范围 |",
        "| --- | --- | ---: | ---: | ---: | ---: |",
    ])
    for source, (n, m, _) in BENCHMARKS.items():
        for condition, label in CONDITIONS.items():
            rows = group(source, "GEMS", condition)
            low, middle, high = [fmean(complement(r, d) for r in rows) for d in (-0.0005, 0, 0.0005)]
            name = "CASF2016" if source == "Fig5" else "CASF2013"
            lines.append(f"| {name} | {label} | {average(rows):.4f} ({n}) | "
                         f"{average(rows, 'subset_rmse'):.4f} ({m}) | {middle:.5f} ({n-m}) | "
                         f"{low:.5f} – {high:.5f} |")
    lines.extend([
        "",
        "从原始到完整清理，两套测试集的全体 RMSE 都升高，低相似子集却都下降。"
        "因此，用全体均值判断低相似对象上的变化，会把方向判反。"
        "三组训练的配置编号、数据量和组成有别，这些差值不能单独归因于去重。",
        "",
        "假设每次运行对全体和嵌套子集使用同一批预测且每个对象等权。"
        "设两者的 RMSE 分别为 F 和 S，余下对象的 RMSE 为 √[(NF²−MS²)/(N−M)]。"
        "每个种子先分别计算，再平均。把 F 减 0.0005 且 S 加 0.0005 得到下界，反过来得到上界。"
        "范围只反映输入三位小数的舍入，未计抽样和模型不确定性。",
        "",
        "图 3 与图 5 的训练汇总不同，不能跨图配对。五次训练重用测试对象，不能当五个独立测试队列。"
        "附表的额外方法、子集和运行次数均未加入 H013 的覆盖率分母。",
        "",
        "## 低相似对象占多大权重时，结论会反转？",
        "",
        "保持每个子集内部的对象等权，五次运行等权，只改变低相似子集的总权重 w。"
        "这里改用平均 **MSE**（pK²），即逐次 RMSE 先平方再取均值。差值均为完整 CleanSplit 减原始。",
        "",
        "| 测试集 | 实际占比 | 低相似子集差值 | 其余对象差值 | 打平权重 | 舍入范围 | 权重 70% 时的差值 |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: |",
    ])
    for source in BENCHMARKS:
        before, after = (group(source, "GEMS", t) for t in SPLITS)
        p, subset, other, weight = crossing(before, after)
        low, high = [crossing(before, after, d)[-1] for d in (-0.0005, 0.0005)]
        name = "CASF2016" if source == "Fig5" else "CASF2013"
        lines.append(f"| {name} | {p:.2%} | {subset:+.5f} | {other:+.5f} | {weight:.2%} | "
                     f"{low:.2%} – {high:.2%} | {0.7*subset + 0.3*other:+.5f} |")
    lines.extend([
        "",
        "设两组差值依次为 A、B，则加权差为 wA + (1−w)B，打平权重为 B/(B−A)。"
        "权重超过此值时，清理后模型的加权 MSE 较小。举例说，若都给低相似子集 70% 权重，"
        "CASF2016 的比较会反转，CASF2013 仍是原始模型误差较小。",
        "",
        "设原样本占比为 p，全体差值为 D。打平权重也可写成 p + (1−p)D/(D−A)。"
        "当 A < 0 < D 时，它随 A、D 各自单调递增。计算上下界时，"
        "把清理后全部 RMSE 向同一方向移动 0.0005，原始值向相反方向移动同样幅度。"
        "这是对固定预测的评价权重敏感性分析，未估计新队列的实际组成，也未重训模型。",
    ])
    return "\n".join(lines) + "\n"


def verify_ladders(records):
    """Link every CASF2016 score used in the main table back to the same aggregation."""
    with (ROOT / "data/ladders.csv").open(encoding="utf-8-sig", newline="") as stream:
        items = [r for r in csv.DictReader(stream) if r["doi"] == "10.1038/s42256-025-01124-5"]
    require(len(items) == 14, "CASF2016 coverage changed")
    for row in items:
        field = "r" if row["ladder_id"] == "drug-2" else "rmse"
        method = next((m for m in MODELS if row["method"].startswith(m)), None)
        if row["method"].startswith("Search top5 complexes"):
            source, method = "S9", "Top 5 Complexes"
        else:
            source = "Fig5" if method == "GEMS" and field == "rmse" else "Fig3"
        condition = {"reported": "original", "corrected": "clean"}[row["role"]]
        matched = [r for r in records if (r["source"], r["model"], r["train"]) == (source, method, condition)]
        require(matched and row["n"] == "285", f"Unmatched score {method}, {field}")
        require(row["level"] == ("B" if method == "GEMS" else "A"), f"Wrong level {method}")
        digits = len(row["value"].split(".")[1])
        require(digits >= 3, "Insufficient precision")
        close(round(average(matched, field), digits), row["value"], f"{source} {method} {condition} {field}")


def output(path, content, check):
    if check:
        require(path.read_text(encoding="utf-8") == content, f"Out of date: {path}")
    else:
        path.write_text(content, encoding="utf-8", newline="\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="folder containing MOESM 3, 4, 6 and 9")
    parser.add_argument("--check", action="store_true", help="verify without writing")
    args = parser.parse_args()
    if args.source:
        records = extract(args.source)
    else:
        with CSV.open(encoding="utf-8", newline="") as stream:
            records = list(csv.DictReader(stream))
    content = render(records)
    verify_ladders(records)
    if args.source:
        buffer = StringIO()
        writer = csv.DictWriter(buffer, FIELDS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
        output(CSV, buffer.getvalue(), args.check)
    output(REPORT, content, args.check)
    mode = "verified" if args.check else "generated"
    print(f"CASF {mode} from {'4 source workbooks' if args.source else 'offline CSV'}: {len(records)} records")


if __name__ == "__main__":
    main()
