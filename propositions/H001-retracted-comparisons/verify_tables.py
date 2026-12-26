"""Independently read the four score tables from PMC JATS and compare with scores.csv."""

import argparse
import csv
import re
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path


DATA = Path(__file__).resolve().parent / "data"


def read_xml(pmcid, folder):
    if folder:
        return (folder / f"{pmcid}.xml").read_bytes()
    urls = (
        "https://pmc.ncbi.nlm.nih.gov/api/oai/v1/mh/?verb=GetRecord"
        f"&identifier=oai:pubmedcentral.nih.gov:{pmcid[3:]}&metadataPrefix=pmc",
        f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML",
    )
    for url in urls:
        try:
            with urllib.request.urlopen(url, timeout=20) as response:
                xml = response.read()
            if b"<table-wrap" in xml:
                return xml
        except OSError:
            continue
    raise RuntimeError(f"{pmcid} 无法获取公开 JATS，未完成核对")


def text(node):
    return " ".join("".join(node.itertext()).split())


def extract(case, xml):
    cid = case["case_id"]
    article = ET.fromstring(xml)
    for node in article.iter():
        node.tag = node.tag.split("}")[-1]
    doi = article.findtext(".//article-meta/article-id[@pub-id-type='doi']")
    if not doi or doi.lower() != case["citing_doi"]:
        raise ValueError(f"{cid} DOI 不匹配")
    anchor = case["source_url"].split("#")[1]
    table = article.find(f".//table-wrap[@id='{anchor}']")
    if table is None or text(table.find("label")).rstrip(".") != "Table " + case["table"]:
        raise ValueError(f"{cid} 表号或锚点不匹配")
    for i, row in enumerate(table.findall(".//tbody/tr"), 1):
        cells = [text(c) for c in row]
        ref = row.find(".//xref[@ref-type='bibr']")
        ref_no = text(ref) if ref is not None else ""
        # C06 merges two header cells. The accuracy is always just before XAI.
        if cid == "C06":
            score = cells[-2]
            group = "" if ref_no else next(c for c in cells if c.startswith("Dataset "))
        elif cid == "C09":
            score = re.search(r"Accuracy:?\s*([0-9.]+|N/A)", cells[-1]).group(1)
            group = cells[3]
        elif cid in ("C04", "C05"):
            score = cells[-1].rstrip("%")
            group = cells[2]
        else:
            raise ValueError(f"{cid} 需要定义原表列映射")
        yield [cid, str(i), ref_no, group, score]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-dir", type=Path, help="Offline folder containing PMC<number>.xml")
    args = parser.parse_args()
    with (DATA / "cases.csv").open(encoding="utf-8-sig", newline="") as f:
        cases = [c for c in csv.DictReader(f) if c["decision"] == "compare"]
    with (DATA / "scores.csv").open(encoding="utf-8-sig", newline="") as f:
        expected = list(csv.reader(f))[1:]
    actual = []
    for case in cases:
        pmcid = re.search(r"PMC\d+", case["source_url"]).group()
        actual.extend(extract(case, read_xml(pmcid, args.xml_dir)))
    if actual != expected:
        for a, b in zip(actual, expected):
            if a != b:
                raise SystemExit(f"首个差异  JATS {a}  CSV {b}")
        raise SystemExit(f"行数差异  JATS {len(actual)}  CSV {len(expected)}")
    print(f"已比对 {len(cases)} 张 PMC 原表，共 {len(actual)} 行，与 scores.csv 一致。")


if __name__ == "__main__":
    main()
