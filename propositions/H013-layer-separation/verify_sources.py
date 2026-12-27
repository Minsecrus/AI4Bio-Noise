"""Check Ross Table 3, repeat estimates and Kalliokoski's conversion against H013."""
import argparse
import csv
import math
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROSS = "10.1038/s42004-023-01019-9"
KALLIO = "10.1371/journal.pone.0061007"
URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/{}/fullTextXML"


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def article(folder, pmcid, doi, download):
    path = folder / (pmcid + ".xml")
    if path.exists():
        payload = path.read_bytes()
    elif download:
        with urllib.request.urlopen(URL.format(pmcid), timeout=60) as reply:
            payload = reply.read()
    else:
        raise FileNotFoundError(f"缺少 {path}，可用 --download 获取原文")
    root = ET.fromstring(payload)
    ids = {node.text for node in root.findall("./front/article-meta/article-id")}
    require({doi, pmcid} <= ids, f"{path} 原文身份不符")
    if not path.exists():
        folder.mkdir(parents=True, exist_ok=True)
        path.write_bytes(payload)
    return root


def content(node):
    return " ".join("".join(node.itertext()).split())


def rows(root, table_id):
    matches = root.findall(f".//table-wrap[@id='{table_id}']")
    require(len(matches) == 1, f"缺少唯一表 {table_id}")
    return [[content(cell) for cell in row] for row in matches[0].findall(".//tr")]


def paragraph(root, path, tokens):
    require(any(all(word in content(p) for word in tokens) for p in root.findall(path)),
            f"未在 {path} 同段找到 {tokens}")


def verify_sites(root, ladders):
    paragraph(root, ".//body//p", ["58 features evaluated", "0.069", "56 features", "51 (91.1%)", "20 (35.7%)"])
    for i, target in enumerate(("genomic ancestry", "3-year PFS", "ALK fusion", "RHOA", "mucinous histology"), 4):
        pair = [r for r in ladders if r["ladder_id"] == f"preclinical-{i}"]
        require(len(pair) == 2 and {r["role"] for r in pair} == {"reported", "corrected"}, "病理记录缺失")
        before, after = sorted(pair, key=lambda r: r["role"], reverse=True)
        require(all(r["doi"] == "10.1038/s41467-021-24698-1" and r["level"] == "A" for r in pair)
                and before["n"] == after["n"] and before["dataset"] == after["dataset"], "病理来源不一致")
        bridge = " versus preserved-site AUROC of " if i == 4 else " versus "
        pattern = f"n = {before['n']}, AUROC {before['value']}{bridge}{after['value']},"
        paragraph(root, ".//body//p", [target, before["dataset"], pattern])
    print("H013 病理 5 项的分母与 AUROC 已同正文核对")


def verify(ross, kallio, ladders):
    require(rows(ross, "Tab2")[-1][-2:] == ["Total", "1237"], "FEP 配体数不符")
    require([r[1] for r in rows(ross, "Tab4")[1:]] == ["26", "30", "6"], "跨检测比较数不符")
    metrics = rows(ross, "Tab3")
    require(metrics[0] == ["Accuracy metric", "Experimental survey", "FEP+ benchmark"], "表 3 列顺序不符")
    for name, expected in (("Pairwise RMSE", ["0.91", "1.25"]), ("Kendall τ", ["0.71", "0.51"])):
        found = [[v.split()[0] for v in r[1:]] for r in metrics[1:] if r[0].startswith(name)]
        require(found == [expected], f"表 3 {name} 不符")
    paragraph(ross, ".//body//p", ["13,732", "pairwise", "FEP+"])
    paragraph(ross, ".//body//p", ["Table 3", "mean pairwise error", "1.26"])
    paragraph(ross, ".//body//p", ["Supplementary Table 5", "350 compounds", "15 experimental assays",
                                   "standard deviations is 0.23", "approximately 0.33", "square root of 2"])
    paragraph(ross, ".//body//p", ["0.85", "528 pairs", "0.79", "324 pairs"])
    require(round(math.sqrt(2) * 0.23, 2) == 0.33, "两次读数之差的换算失败")
    paragraph(kallio, ".//sec[@id='s2b']//p", ["σ", "pairs of measurements were divided by √2"])
    result = ".//sec[@id='s3']//p"
    fitted = rows(kallio, "pone-0061007-t003")
    require(fitted[0][-1] == "2.5" and fitted[-1][0] == "ΔpKi" and fitted[-1][-1] == "σ = 0.68",
            "pKi 表 3 截断拟合值不符")
    paragraph(kallio, result, ["dividing by √2", "ΔpKi", "<2.5", "0.47", "0.54", "version 12"])
    paragraph(kallio, result, ["ΔpIC50 = 2.5", "σpIC50 = 0.68"])
    checks = [
        ("drug-3", "reported", "1.25", "13732", "A", ROSS),
        ("drug-3", "ceiling", "0.91", "62", "B", ROSS),
        ("drug-3", "reference", "0.33", "350", "B", ROSS),
        ("drug-3", "ceiling", "0.85", "528", "B", ROSS),
        ("drug-3", "ceiling", "0.79", "324", "B", ROSS),
        ("drug-4", "reported", "0.51", "1237", "A", ROSS),
        ("drug-4", "ceiling", "0.71", "62", "B", ROSS),
        ("drug-1", "reference", "0.68", "", "C", KALLIO),
        ("protein-6", "reference", "0.47", "", "C", KALLIO),
        ("drug-1", "reference", "0.54", "", "C", "10.1021/jm300131x"),
    ]
    fields = ("ladder_id", "role", "value", "n", "level", "doi")
    got = [tuple(r[k] for k in fields) for r in ladders]
    for item in checks:
        require(got.count(item) == 1, f"合并表记录不符 {item}")
    print(f"H013 两篇原文及 {len(checks)} 行合并数据核对通过。0.54 由后文引述交叉检查。")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=HERE.parents[1] / "data/raw/tier1_fulltext/H013")
    parser.add_argument("--peer", type=Path, help="另核查 Howard 等五个任务的原文与合并记录")
    parser.add_argument("--download", action="store_true", help="仅下载本地缺少的开放原文")
    args = parser.parse_args()
    with (HERE / "data/ladders.csv").open(encoding="utf-8-sig", newline="") as source:
        ladders = list(csv.DictReader(source))
    verify(article(args.source, "PMC10576784", ROSS, args.download),
           article(args.source, "PMC3628986", KALLIO, args.download), ladders)
    if args.peer:
        verify_sites(article(args.peer, "PMC8292530", "10.1038/s41467-021-24698-1", args.download), ladders)
