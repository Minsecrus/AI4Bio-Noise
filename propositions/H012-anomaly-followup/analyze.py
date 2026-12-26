"""Audit the frozen H012 screening log and recompute aggregate sensitivity results."""
import argparse
import csv
import hashlib
import json
from collections import Counter
from fractions import Fraction
from pathlib import Path
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent
BASE = "https://conjectures.claude.com/genome-gazing/"
SOURCES = {
    "linc03112.json": "bb384c7ee020ab27c4fcd9bd2c11b0776d8a70efd32489cbe23aeb2df7574372",
    "anemone.json": "d9bf31fb08638c78f5f1581e2f661ef7c44d1cd1ac105f29eb273475a67493b9",
    "PMC7162821.1.xml": "c3938289d20ad5333788aac784adb1d703eaf9333a19792793c5cd54a2b2416f",
    "PMC12344493.1.xml": "976205a4e4fb93dafe104d83766a455b1d654a85eb38ca5e26a1cf0aa4d1948c",
}


def require(test, message):
    if not test:
        raise ValueError(message)


def read(name):
    with (HERE / "data" / (name + ".csv")).open(encoding="utf-8-sig", newline="") as f:
        rows = csv.reader(f)
        next(rows)
        return list(rows)


def verify_sources(folder):
    for name, sha in SOURCES.items():
        require(hashlib.sha256((folder / name).read_bytes()).hexdigest() == sha, name)

    def first(name):
        return json.loads((folder / name).read_bytes())["reports"][0]

    gene = first("linc03112.json")["gene"]
    require((str(gene["gene_id"]), gene["symbol"], gene["type"]) ==
            ("101928092", "LINC03112", "ncRNA"), "NCBI Gene 不符")
    record = first("anemone.json")
    require(record["accession"] == "GCA_044327215.1" and
            record["organism"]["organism_name"] == "Cryptodendrum adhaesivum" and
            record["assembly_info"]["biosample"]["accession"] == "SAMN42720082", "组装登记不符")
    for article, doi in [("7162821", "10.1038/s41586-020-2007-4"),
                         ("12344493", "10.1093/molbev/msaf176")]:
        xml = ET.parse(folder / f"PMC{article}.1.xml")
        require(xml.findtext(".//article-id[@pub-id-type='doi']") == doi, doi)
        if article == "12344493":
            para = " ".join("".join(xml.find("body").itertext()).split())
            require("all four dinucleotide contexts were methylated at similar levels" in para,
                    "第 119 号引用的原文口径变化")


def screen(catalog, decisions):
    pages = {}
    require([int(r[0]) for r in catalog] == list(range(1, 15)), "目录缺页")
    for page, ids in catalog:
        values = [int(x) for x in ids.split(",")]
        require(len(values) == (10 if page == "14" else 20), page)
        for number in values:
            require(number > 0 and number not in pages, f"目录编号重复或错误 {number}")
            pages[number] = int(page)
    ledger = {}
    for decision, ids, reason in decisions:
        require(decision in ("include", "exclude") and reason, ids)
        for number in map(int, ids.split(",")):
            require(number in pages and number not in ledger, f"缺页或重复筛查 {number}")
            ledger[number] = (decision, reason)
    selected = sorted(i for i, row in ledger.items() if row[0] == "include")
    require(len(selected) == 5, "应有五个入选编号")
    require(sorted(ledger) == sorted(i for i in pages if i <= selected[-1]), "遗漏、越界或过早停止")
    return pages, ledger, selected


def link(i):
    return f"[{i}]({BASE}{i})"


def screening_report(pages, ledger, selected):
    stop = selected[-1]
    gaps = sorted(set(range(1, stop + 1)) - pages.keys())
    lines = [
        "# H012 按编号筛查记录", "", "[研究说明](../README.md) · [目录快照](../data/catalog.csv) · "
        "[分组录入](../data/screening.csv)", "",
        f"目录 {len(pages)} 条。按链接编号递增至 {stop}，筛查 {len(ledger)} 条，"
        f"纳入 {len(selected)} 条，排除 {len(ledger)-len(selected)} 条。"
        f"余下 {len(pages)-len(ledger)} 条未纳入本次连续筛查。", "",
        "这一段中目录没有以下编号，未补造条目。", "", "、".join(map(str, gaps)), "",
        "页码取自 2026 年 12 月 26 日未加筛选的目录。点击编号查看原始条目。", "",
        "| 顺序 | 编号 | 目录页 | 结论 | 理由 |", "| ---: | ---: | ---: | --- | --- |",
    ]
    for idx, i in enumerate(sorted(ledger), 1):
        decision, reason = ledger[i]
        label = "纳入" if decision == "include" else "排除"
        lines.append(f"| {idx} | {link(i)} | {pages[i]} | {label} | {reason} |")
    return "\n".join(lines) + "\n"


def values():
    out = {}
    for key, metric, num, den, unit in read("contrasts"):
        x, n = int(num), int(den)
        require(metric not in out and 0 <= x <= n and n > 0, metric)
        if unit == "rounded_percent":
            require(n == 100, "百分数不能当实测样本数")
        require((key, unit) in {("22", "species"), ("22", "predictions"), ("25", "rounded_percent"),
                                ("25", "footprints"), ("122", "assemblies")}, metric)
        out[metric] = (x, n)
    require(len(out) == 12 and out["human"][1] == out["human_overlap"][1], "对照分母不符")
    return out


def result(ledger, selected):
    claims = read("claims")
    counts = Counter(int(row[0]) for row in claims)
    require(sorted(counts) == selected and len({tuple(row[:2]) for row in claims}) == len(claims),
            "入选编号与主张不对应")
    require(all(len(c) == 7 and all(c) for c in claims), "主张字段不全")
    supported = read("supported")
    extra = [int(row[0]) for row in supported]
    require(sorted(extra) == [31, 32, 33, 34] and all(ledger[i][0] == "exclude" for i in extra),
            "官网标签组与连续入选组混合或缺项")
    searches = read("searches")
    require([int(row[0]) for row in searches] == selected and
            all(engine == "Europe PMC" and query and hits == "0" for _, engine, query, hits in searches),
            "检索快照不符")
    lines = [
        "# H012 复算及证据对照", "", "[研究说明](../README.md) · [逐条筛查](screening.md) · "
        "[字段与来源](../data/README.md)", "",
        f"按编号入选 {len(selected)} 条，拆为 {len(claims)} 项主张。同一条目的不同主张并不独立。", "",
        "## 观察范围改变后，哪些判断会变", "",
        "### 第 22 号，图 3a 列出的三个样本", "",
        "以候选家族和传统受体两类转录量之和为分母。单位为每百万转录本数（TPM）。", "",
        "| 样本 | 候选家族 | 传统受体 | 候选占两类之和 |", "| --- | ---: | ---: | ---: |",
    ]
    shark = read("shark")
    require(len({row[1] for row in shark}) == len(shark) == 3, "图 3a 应有三个例子")
    for fig, name, x, y in shark:
        a, b = int(x), int(y)
        require(fig == "3a" and min(a, b) > 0, name)
        lines.append(f"| {name} | {a:,} | {b:,} | {a/(a+b):.2%} |")
    v = values()

    def label(metric):
        a, b = v[metric]
        return f"{a}/{b}"

    def ratio(metric):
        return Fraction(*v[metric])

    coral = ratio("coral")
    retained = ratio("anemone_included")
    x, n = v["anemone_included"]
    y, m = v["anemone_excluded"]
    all_records = Fraction(x+y, n+m)
    a, ref, b = (v[k][0] for k in ("rat_in_frame", "known_in_frame", "rat_without_peak"))
    lines.extend([
        "", "这些是展示用的三份样本。原文另报格陵兰鲨两份盲测材料约 97%。"
        f"将另两种候选也列入的探索比较中，{label('expanded_below_half')} 个物种的占比低于一半。"
        f"细胞类型预测符合 {label('cell_type_met')} 项。各自的分析单位不同。", "",
        "### 第 25 号，单一峰值对大鼠观察结果的影响", "",
        f"一个位置贡献 {label('peak')} 个足迹（{float(ratio('peak')):.2%}）。"
        f"包含和剔除该位置时，处在预期阅读框中的比例分别为 {a}% 和 {b}%。"
        f"以原报告的已知基因 {ref}% 固定作参照，差值从 {a-ref:+d} 变为 {b-ref:+d} 个百分点。"
        "参照组没有同步去峰，不能从这个差变化推断两组的统计差异。", "",
        f"另一物种及人体材料分列。猕猴 {label('macaque')}（{float(ratio('macaque')):.2%}），"
        f"人细胞系 {label('human')}（{float(ratio('human')):.2%}），"
        f"同一人细胞系另有 {label('human_overlap')} 符合重叠阅读框。", "",
        "### 第 122 号，按登记保留有争议的组装", "",
        "| 海葵组口径 | 石珊瑚检出 | 海葵检出 | 检出率差，百分点 |",
        "| --- | ---: | ---: | ---: |",
        f"| 条目排除一份后 | {label('coral')} | {x}/{n} | {float(coral-retained)*100:.2f} |",
        f"| 按原登记纳回 | {label('coral')} | {x+y}/{n+m} | {float(coral-all_records)*100:.2f} |",
        "", "组装数不等于物种数。差值只描述首次搜索中的组装，纳回是本项目的敏感性分析。", "",
        "## 逐项主张的当前证据", "",
        "内部支持包括原作者在同一项目中的其他观察。留出样本支持也不等于第三方复验。", "",
        "| 编号 | 主张 | 支持 | 相反证据或局限 | 判断 | 还需要什么 |",
        "| --- | --- | --- | --- | --- | --- |",
    ])
    for i, claim, _, positive, negative, status, needed in claims:
        lines.append(f"| {link(i)} | {claim} | {positive} | {negative} | {status} | {needed} |")
    lines.extend([
        "", "## 附加核查，官网列为已有实验支持的四条", "",
        "按官网状态另行选取。每一条均由 Anthropic 报告测试，不能计为四次第三方复验。", "",
        "| 编号 | 检测时间 | 观察所得 | 尚不能推出 |", "| --- | --- | --- | --- |",
    ])
    for i, tag, by, period, observation, limit in supported:
        require(tag == "Supported findings" and by == "Anthropic", i)
        lines.append(f"| {link(i)} | {period} | {observation} | {limit} |")
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--source", type=Path)
    args = parser.parse_args()
    if args.source:
        verify_sources(args.source)
    pages, ledger, selected = screen(read("catalog"), read("screening"))
    outputs = {"screening.md": screening_report(pages, ledger, selected),
               "report.md": result(ledger, selected)}
    for filename, output in outputs.items():
        path = HERE / "results" / filename
        if args.check:
            require(path.read_text(encoding="utf-8") == output, f"需更新 {filename}")
        else:
            path.parent.mkdir(exist_ok=True)
            path.write_text(output, encoding="utf-8")
    print(f"H012 OK: {len(pages)} catalog IDs, {len(ledger)} screened, selected {selected}")


if __name__ == "__main__":
    main()
